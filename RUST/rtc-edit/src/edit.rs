//! Making a new scene, and adding and deleting shapes and lights, as pure
//! edits of a `SceneDescription`, plus moving the tree's folds to follow them.

use crate::tree::{Node, shape_at};
use rtc_rust::scene::{
    CameraDescription, CsgOp, LightDescription, MaterialDescription, SceneDescription,
    ShapeDescription, ShapeKind, TransformOp,
};
use std::collections::HashSet;

/// Something the editor can add.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Item {
    Sphere,
    Cube,
    Plane,
    Cylinder,
    Cone,
    Light,
}

impl Item {
    /// The item an "add" key names.
    pub fn from_key(c: char) -> Option<Item> {
        match c {
            's' => Some(Item::Sphere),
            'c' => Some(Item::Cube),
            'p' => Some(Item::Plane),
            'y' => Some(Item::Cylinder),
            'o' => Some(Item::Cone),
            'l' => Some(Item::Light),
            _ => None,
        }
    }
}

/// What `w` wraps the selected shape in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Wrap {
    Group,
    Csg,
}

impl Wrap {
    /// The wrap a key after `w` names: `g` group, `c` CSG.
    pub fn from_key(c: char) -> Option<Wrap> {
        match c {
            'g' => Some(Wrap::Group),
            'c' => Some(Wrap::Csg),
            _ => None,
        }
    }
}

/// The sphere Add Sphere makes, also a new CSG's right side.
fn new_sphere() -> ShapeDescription {
    shape(
        ShapeKind::Sphere,
        vec![TransformOp::Translate([0., 1., 0.])],
    )
}

fn point_light() -> LightDescription {
    LightDescription::Point {
        position: [-10., 10., -10.],
        intensity: [1., 1., 1.],
    }
}

fn shape(kind: ShapeKind, transform: Vec<TransformOp>) -> ShapeDescription {
    ShapeDescription {
        shape: kind,
        transform,
        material: Some(MaterialDescription {
            color: Some([0.8; 3]),
            ..Default::default()
        }),
        motion: None,
        comment: None,
    }
}

/// A scene with a camera, a light and a floor.
pub fn new_scene() -> SceneDescription {
    SceneDescription {
        comment: None,
        camera: CameraDescription {
            width: 800,
            height: 600,
            field_of_view: std::f64::consts::FRAC_PI_3,
            from: [0., 1.5, -5.],
            to: [0., 1., 0.],
            up: [0., 1., 0.],
            antialias: None,
            focal_blur: None,
            motion_blur: None,
        },
        light: Some(point_light()),
        lights: None,
        settings: Default::default(),
        shapes: vec![ShapeDescription {
            shape: ShapeKind::Plane,
            transform: vec![],
            material: None,
            motion: None,
            comment: None,
        }],
    }
}

/// Adds `item` to `desc` next to `selected` and returns the node it is at.
/// A shape goes at the end of a selected group, else right after the
/// selected shape; a CSG's children are fixed, so a shape directly in one
/// goes after the (outermost) CSG. Without a selected shape it goes at the
/// end of the scene. A light goes at the end of the lights.
pub fn add(desc: &mut SceneDescription, selected: Option<&Node>, item: Item) -> Node {
    let new = match item {
        Item::Light => return push_light(desc, point_light()),
        Item::Sphere => new_sphere(),
        Item::Cube => shape(ShapeKind::Cube, vec![TransformOp::Translate([0., 1., 0.])]),
        Item::Plane => shape(ShapeKind::Plane, vec![]),
        Item::Cylinder => shape(
            ShapeKind::Cylinder {
                min: Some(0.),
                max: Some(1.),
                closed: true,
            },
            vec![],
        ),
        Item::Cone => shape(
            ShapeKind::Cone {
                min: Some(0.),
                max: Some(1.),
                closed: true,
            },
            vec![],
        ),
    };
    put(desc, place(desc, selected), new)
}

/// `light` at the end of the lights (a single `light` becomes a list).
fn push_light(desc: &mut SceneDescription, light: LightDescription) -> Node {
    let mut lights = match (desc.light.take(), desc.lights.take()) {
        (Some(l), _) => vec![l],
        (None, Some(lights)) => lights,
        (None, None) => vec![],
    };
    lights.push(light);
    let at = lights.len() - 1;
    desc.lights = Some(lights);
    Node::Light(at)
}

/// Where `add` puts a new shape with `selected` selected.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Place {
    /// At the end of the group at this path.
    Into(Vec<usize>),
    /// Right after the shape at this path (a CSG's side counts as its
    /// outermost CSG).
    After(Vec<usize>),
    /// At the end of the scene: nothing, a light or a heading selected.
    End,
}

/// Where a new shape goes: into a selected group, else right after the
/// selected shape (after the outermost CSG for a CSG's side), else at the
/// end of the scene.
pub fn place(desc: &SceneDescription, selected: Option<&Node>) -> Place {
    match selected {
        Some(Node::Shape(path)) => match shape_at(desc, path) {
            Some(ShapeDescription {
                shape: ShapeKind::Group { .. },
                ..
            }) => Place::Into(path.clone()),
            Some(_) => Place::After(outside_csgs(desc, path)),
            None => Place::End,
        },
        _ => Place::End,
    }
}

/// `path`, or the outermost CSG it is a side of.
fn outside_csgs(desc: &SceneDescription, path: &[usize]) -> Vec<usize> {
    let mut path = path.to_vec();
    while path.len() > 1 && is_csg(shape_at(desc, &path[..path.len() - 1])) {
        path.pop();
    }
    path
}

/// Put `new` at `place` and return its node.
fn put(desc: &mut SceneDescription, place: Place, new: ShapeDescription) -> Node {
    match place {
        Place::End => {
            desc.shapes.push(new);
            Node::Shape(vec![desc.shapes.len() - 1])
        }
        Place::Into(mut path) => {
            let ShapeKind::Group { children } = &mut shape_at_mut(desc, &path).shape else {
                unreachable!("place says Into only for a group")
            };
            children.push(new);
            path.push(children.len() - 1);
            Node::Shape(path)
        }
        Place::After(mut path) => {
            let at = path.pop().expect("a shape path is not empty") + 1;
            let siblings = if path.is_empty() {
                &mut desc.shapes
            } else {
                match &mut shape_at_mut(desc, &path).shape {
                    ShapeKind::Group { children } => children,
                    _ => unreachable!("only a group or the scene holds a list of shapes"),
                }
            };
            siblings.insert(at, new);
            path.push(at);
            Node::Shape(path)
        }
    }
}

/// Copy the shape or light at `node`; returns the copy's node. A shape's
/// copy goes right after it (after the outermost CSG for a CSG's side;
/// after, not into, a group), with red flipped on every shape in it; a
/// light's goes at the end of the lights.
pub fn duplicate(desc: &mut SceneDescription, node: &Node) -> Result<Node, String> {
    match node {
        Node::Shape(path) if shape_at(desc, path).is_some() => {
            let mut copy = shape_at(desc, path).expect("checked").clone();
            flip_all(&mut copy);
            Ok(put(desc, Place::After(outside_csgs(desc, path)), copy))
        }
        Node::Light(i) if *i < light_count(desc) => {
            let light = match (&desc.light, &desc.lights) {
                (Some(l), _) => l.clone(),
                (None, Some(lights)) => lights[*i].clone(),
                (None, None) => unreachable!("light_count is 0"),
            };
            Ok(push_light(desc, light))
        }
        _ => Err("select a shape or light to duplicate".to_string()),
    }
}

/// Flip red where it shows in `shape`: a group's or CSG's own material, if
/// it has one, replaces every material inside it when the scene loads, so
/// that one is flipped; otherwise every shape inside is.
fn flip_all(shape: &mut ShapeDescription) {
    if let (ShapeKind::Group { .. } | ShapeKind::Csg { .. }, Some(m)) =
        (&shape.shape, &mut shape.material)
    {
        m.color = Some(flip_red(m.color.unwrap_or([1.0; 3])));
        return;
    }
    match &mut shape.shape {
        ShapeKind::Group { children } => children.iter_mut().for_each(flip_all),
        ShapeKind::Csg { left, right, .. } => {
            flip_all(left);
            flip_all(right);
        }
        _ => {
            let m = shape.material.get_or_insert_with(Default::default);
            m.color = Some(flip_red(m.color.unwrap_or([1.0; 3])));
        }
    }
}

/// `color` with red flipped: 1 − red, red clamped to 0..1.
fn flip_red(color: [f64; 3]) -> [f64; 3] {
    [1.0 - color[0].clamp(0.0, 1.0), color[1], color[2]]
}

/// Put the shape at `node` inside a new group, or make it the left side of
/// a new difference CSG whose right side is Add Sphere's sphere. The new
/// parent, with no transform, material or comment, takes the shape's place
/// (at the top level, in a group, or as a CSG's left or right side), so
/// nothing moves. Returns the new parent's node.
pub fn wrap(desc: &mut SceneDescription, node: &Node, how: Wrap) -> Result<Node, String> {
    let path = match node {
        Node::Shape(path) if shape_at(desc, path).is_some() => path,
        _ => return Err("select a shape to wrap".to_string()),
    };
    let slot = shape_at_mut(desc, path);
    let inner = std::mem::replace(slot, shape(ShapeKind::Group { children: vec![] }, vec![]));
    slot.material = None;
    slot.shape = match how {
        Wrap::Group => ShapeKind::Group {
            children: vec![inner],
        },
        Wrap::Csg => ShapeKind::Csg {
            operation: CsgOp::Difference,
            left: Box::new(inner),
            right: Box::new(new_sphere()),
        },
    };
    Ok(node.clone())
}

/// After wrapping the shape at `at`: the folds of that shape and of what is
/// inside it move one level down, under `at` + [0]. Other folds stay.
pub fn nest(folded: &mut HashSet<Node>, at: &[usize]) {
    let moved: Vec<Node> = folded
        .iter()
        .filter(|n| matches!(n, Node::Shape(p) if p.starts_with(at)))
        .cloned()
        .collect();
    // All out before any in: a moved fold can land where another was.
    for node in &moved {
        folded.remove(node);
    }
    for node in moved {
        if let Node::Shape(p) = node {
            let mut q = at.to_vec();
            q.push(0);
            q.extend_from_slice(&p[at.len()..]);
            folded.insert(Node::Shape(q));
        }
    }
}

/// Why `node` can't be deleted, if it can't.
pub fn can_delete(desc: &SceneDescription, node: &Node) -> Result<(), String> {
    match node {
        Node::Shape(path) if shape_at(desc, path).is_some() => {
            if path.len() > 1 && is_csg(shape_at(desc, &path[..path.len() - 1])) {
                Err("a CSG needs both its shapes".to_string())
            } else {
                Ok(())
            }
        }
        Node::Light(i) if *i < light_count(desc) => {
            if light_count(desc) == 1 {
                Err("a scene needs a light".to_string())
            } else {
                Ok(())
            }
        }
        _ => Err("nothing to delete".to_string()),
    }
}

fn light_count(desc: &SceneDescription) -> usize {
    match (&desc.light, &desc.lights) {
        (Some(_), _) => 1,
        (None, Some(lights)) => lights.len(),
        (None, None) => 0,
    }
}

/// Deletes `node` and returns the node to select afterwards: the next
/// sibling, else the previous one, else the parent.
pub fn delete(desc: &mut SceneDescription, node: &Node) -> Result<Node, String> {
    can_delete(desc, node)?;
    match node {
        Node::Light(i) => {
            let lights = desc.lights.as_mut().expect("more than one light is a list");
            lights.remove(*i);
            Ok(Node::Light(if *i < lights.len() { *i } else { *i - 1 }))
        }
        Node::Shape(path) => {
            let (&at, parent) = path.split_last().expect("a shape path is not empty");
            let siblings = if parent.is_empty() {
                &mut desc.shapes
            } else {
                match &mut shape_at_mut(desc, parent).shape {
                    ShapeKind::Group { children } => children,
                    _ => unreachable!("only a group or the scene holds a list of shapes"),
                }
            };
            siblings.remove(at);
            let mut next = parent.to_vec();
            if at < siblings.len() {
                next.push(at);
            } else if at > 0 {
                next.push(at - 1);
            } else if parent.is_empty() {
                return Ok(Node::Shapes);
            }
            Ok(Node::Shape(next))
        }
        _ => unreachable!("can_delete accepts only shapes and lights"),
    }
}

/// The nodes that must be unfolded for `node` to show: its enclosing groups
/// and the `Shapes` or `Lights` heading.
pub fn ancestors(node: &Node) -> Vec<Node> {
    match node {
        Node::Light(_) => vec![Node::Lights],
        Node::Shape(p) => {
            let mut out = vec![Node::Shapes];
            out.extend((1..p.len()).map(|n| Node::Shape(p[..n].to_vec())));
            out
        }
        _ => vec![],
    }
}

/// Moves the folded shapes after an insert at `at` (`by = 1`) or a delete at
/// `at` (`by = -1`): the later siblings, and what is inside them, change
/// index. The folds of a deleted shape and of what was inside it go.
pub fn shift(folded: &mut HashSet<Node>, at: &[usize], by: isize) {
    let Some((&last, parent)) = at.split_last() else {
        return;
    };
    let depth = parent.len();
    *folded = folded
        .drain()
        .filter_map(|node| match node {
            Node::Shape(mut p) if p.len() > depth && p.starts_with(parent) => {
                if by < 0 && p[depth] == last {
                    return None;
                }
                if p[depth] >= last {
                    p[depth] = p[depth]
                        .checked_add_signed(by)
                        .expect("an index stays valid");
                }
                Some(Node::Shape(p))
            }
            other => Some(other),
        })
        .collect();
}

fn is_csg(shape: Option<&ShapeDescription>) -> bool {
    matches!(shape.map(|s| &s.shape), Some(ShapeKind::Csg { .. }))
}

/// The shape a `Node::Shape` path names, which must exist.
fn shape_at_mut<'a>(desc: &'a mut SceneDescription, path: &[usize]) -> &'a mut ShapeDescription {
    let (first, rest) = path.split_first().expect("a shape path is not empty");
    rest.iter().fold(&mut desc.shapes[*first], |shape, &i| {
        match &mut shape.shape {
            ShapeKind::Group { children } => &mut children[i],
            ShapeKind::Csg { left, right, .. } => {
                if i == 0 {
                    left
                } else {
                    right
                }
            }
            _ => panic!("no child {i}"),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::path::Path;

    #[test]
    fn ancestors_lists_what_hides_a_node() {
        assert_eq!(ancestors(&Node::Light(2)), vec![Node::Lights]);
        assert_eq!(
            ancestors(&Node::Shape(vec![1, 0, 3])),
            vec![Node::Shapes, Node::Shape(vec![1]), Node::Shape(vec![1, 0])]
        );
        assert!(ancestors(&Node::Camera).is_empty());
    }

    fn scene() -> SceneDescription {
        let v = json!({
            "camera": {"width": 10, "height": 5, "field_of_view": 1.0,
                       "from": [0, 0, -5], "to": [0, 0, 0], "up": [0, 1, 0]},
            "lights": [
                {"type": "point", "position": [0, 0, -5], "intensity": [1, 1, 1]},
                {"type": "point", "position": [5, 0, -5], "intensity": [1, 1, 1]}
            ],
            "shapes": [
                {"type": "sphere"},
                {"type": "group", "children": [{"type": "cube"}, {"type": "plane"}]},
                {"type": "csg", "operation": "difference",
                 "left": {"type": "group", "children": [{"type": "sphere"}]},
                 "right": {"type": "sphere"}}
            ]
        });
        SceneDescription::from_json(&v.to_string()).unwrap()
    }

    fn single_light_scene() -> SceneDescription {
        let mut desc = scene();
        desc.light = desc.lights.take().map(|mut l| l.remove(0));
        desc
    }

    fn kind(desc: &SceneDescription, path: &[usize]) -> ShapeKind {
        shape_at(desc, path).unwrap().shape.clone()
    }

    fn children_len(desc: &SceneDescription, path: &[usize]) -> usize {
        match kind(desc, path) {
            ShapeKind::Group { children } => children.len(),
            k => panic!("{k:?}"),
        }
    }

    #[test]
    fn the_new_scene_builds_and_reads_back_equal() {
        let d = new_scene();
        assert!(d.build(Path::new(".")).is_ok());
        // serde_json's float parsing can land one ulp off pi/3.
        let mut back = SceneDescription::from_json(&d.to_json()).unwrap();
        assert!((back.camera.field_of_view - d.camera.field_of_view).abs() < 1e-12);
        back.camera.field_of_view = d.camera.field_of_view;
        assert_eq!(back, d);
        assert_eq!(d.camera.width, 800);
        assert_eq!(d.camera.height, 600);
        assert_eq!(d.camera.field_of_view, std::f64::consts::FRAC_PI_3);
        assert_eq!(d.camera.from, [0., 1.5, -5.]);
        assert_eq!(d.camera.to, [0., 1., 0.]);
        assert_eq!(d.camera.up, [0., 1., 0.]);
        assert_eq!(d.light, Some(point_light()));
        assert_eq!(d.lights, None);
        assert_eq!(d.shapes.len(), 1);
        let plane = &d.shapes[0];
        assert_eq!(plane.shape, ShapeKind::Plane);
        assert!(plane.transform.is_empty() && plane.material.is_none());
    }

    #[test]
    fn a_shape_goes_after_the_selected_top_level_shape() {
        let mut d = scene();
        let at = add(&mut d, Some(&Node::Shape(vec![0])), Item::Cube);
        assert_eq!(at, Node::Shape(vec![1]));
        assert_eq!(kind(&d, &[1]), ShapeKind::Cube);
        assert_eq!(d.shapes.len(), 4);
    }

    #[test]
    fn a_shape_goes_after_the_selected_shape_inside_a_group() {
        let mut d = scene();
        let at = add(&mut d, Some(&Node::Shape(vec![1, 0])), Item::Sphere);
        assert_eq!(at, Node::Shape(vec![1, 1]));
        assert_eq!(kind(&d, &[1, 1]), ShapeKind::Sphere);
        assert_eq!(children_len(&d, &[1]), 3);
    }

    #[test]
    fn a_shape_goes_at_the_end_of_a_selected_group() {
        let mut d = scene();
        let at = add(&mut d, Some(&Node::Shape(vec![1])), Item::Cube);
        assert_eq!(at, Node::Shape(vec![1, 2]));
        assert_eq!(kind(&d, &[1, 2]), ShapeKind::Cube);
    }

    #[test]
    fn a_shape_inside_a_csg_goes_after_the_csg() {
        let mut d = scene();
        let before = d.shapes[2].clone();
        let at = add(&mut d, Some(&Node::Shape(vec![2, 1])), Item::Cube);
        assert_eq!(at, Node::Shape(vec![3]));
        assert_eq!(kind(&d, &[3]), ShapeKind::Cube);
        assert_eq!(d.shapes[2], before);
    }

    #[test]
    fn a_group_inside_a_csg_still_takes_a_shape() {
        let mut d = scene();
        let at = add(&mut d, Some(&Node::Shape(vec![2, 0])), Item::Cube);
        assert_eq!(at, Node::Shape(vec![2, 0, 1]));
        assert_eq!(kind(&d, &[2, 0, 1]), ShapeKind::Cube);
    }

    #[test]
    fn with_no_shape_selected_a_shape_goes_at_the_end() {
        for selected in [
            None,
            Some(Node::Camera),
            Some(Node::Lights),
            Some(Node::Light(0)),
            Some(Node::Shapes),
        ] {
            let mut d = scene();
            let at = add(&mut d, selected.as_ref(), Item::Plane);
            assert_eq!(at, Node::Shape(vec![3]), "{selected:?}");
            assert_eq!(kind(&d, &[3]), ShapeKind::Plane);
        }
    }

    #[test]
    fn added_shapes_have_their_defaults_and_build() {
        let translate = vec![TransformOp::Translate([0., 1., 0.])];
        let cap = |closed_kind: fn(Option<f64>, Option<f64>, bool) -> ShapeKind| {
            closed_kind(Some(0.), Some(1.), true)
        };
        let cases = [
            (Item::Sphere, ShapeKind::Sphere, translate.clone()),
            (Item::Cube, ShapeKind::Cube, translate),
            (Item::Plane, ShapeKind::Plane, vec![]),
            (
                Item::Cylinder,
                cap(|min, max, closed| ShapeKind::Cylinder { min, max, closed }),
                vec![],
            ),
            (
                Item::Cone,
                cap(|min, max, closed| ShapeKind::Cone { min, max, closed }),
                vec![],
            ),
        ];
        for (item, expected, transform) in cases {
            let mut d = scene();
            let Node::Shape(path) = add(&mut d, None, item) else {
                panic!("{item:?}")
            };
            let added = shape_at(&d, &path).unwrap();
            assert_eq!(added.shape, expected, "{item:?}");
            assert_eq!(added.transform, transform, "{item:?}");
            assert_eq!(
                added.material,
                Some(MaterialDescription {
                    color: Some([0.8; 3]),
                    ..Default::default()
                }),
                "{item:?}"
            );
            assert!(d.build(Path::new(".")).is_ok(), "{item:?}");
        }
    }

    #[test]
    fn adding_a_light_to_a_single_light_makes_a_list() {
        let mut d = single_light_scene();
        let first = d.light.clone().unwrap();
        let at = add(&mut d, None, Item::Light);
        assert_eq!(at, Node::Light(1));
        assert_eq!(d.light, None);
        assert_eq!(d.lights, Some(vec![first, point_light()]));
    }

    #[test]
    fn a_light_goes_at_the_end_of_the_lights() {
        let mut d = scene();
        let at = add(&mut d, Some(&Node::Light(0)), Item::Light);
        assert_eq!(at, Node::Light(2));
        assert_eq!(d.lights.as_ref().unwrap().len(), 3);
        assert_eq!(d.lights.unwrap()[2], point_light());
    }

    #[test]
    fn item_keys() {
        let keys: Vec<_> = "scpyol".chars().map(Item::from_key).collect();
        assert_eq!(
            keys,
            [
                Some(Item::Sphere),
                Some(Item::Cube),
                Some(Item::Plane),
                Some(Item::Cylinder),
                Some(Item::Cone),
                Some(Item::Light),
            ]
        );
        assert_eq!(Item::from_key('x'), None);
    }

    fn grey_sphere() -> ShapeDescription {
        let mut d = scene();
        d.shapes.clear();
        add(&mut d, None, Item::Sphere);
        d.shapes.remove(0)
    }

    fn same(a: &SceneDescription, b: &SceneDescription) -> bool {
        serde_json::to_value(a).unwrap() == serde_json::to_value(b).unwrap()
    }

    #[test]
    fn wrap_puts_a_top_level_shape_in_a_group() {
        let mut d = scene();
        let old = d.shapes[0].clone();
        assert_eq!(wrap(&mut d, &sh(&[0]), Wrap::Group), Ok(sh(&[0])));
        assert_eq!(d.shapes.len(), 3);
        let ShapeKind::Group { children } = &d.shapes[0].shape else {
            panic!("not a group")
        };
        assert_eq!(children, &vec![old]);
        let parent = &d.shapes[0];
        assert!(parent.transform.is_empty());
        assert!(parent.material.is_none() && parent.comment.is_none() && parent.motion.is_none());
    }

    #[test]
    fn wrap_makes_a_difference_with_a_sphere_on_the_right() {
        let mut d = scene();
        let old = shape_at(&d, &[1, 0]).unwrap().clone();
        assert_eq!(wrap(&mut d, &sh(&[1, 0]), Wrap::Csg), Ok(sh(&[1, 0])));
        let ShapeKind::Csg {
            operation,
            left,
            right,
        } = &shape_at(&d, &[1, 0]).unwrap().shape
        else {
            panic!("not a CSG")
        };
        assert_eq!(*operation, CsgOp::Difference);
        assert_eq!(**left, old);
        assert_eq!(**right, grey_sphere());
        assert_eq!(children_len(&d, &[1]), 2);
    }

    #[test]
    fn wrap_replaces_a_csg_side() {
        for side in [0, 1] {
            let mut d = scene();
            let old = shape_at(&d, &[2, side]).unwrap().clone();
            assert_eq!(
                wrap(&mut d, &sh(&[2, side]), Wrap::Group),
                Ok(sh(&[2, side]))
            );
            let ShapeKind::Group { children } = &shape_at(&d, &[2, side]).unwrap().shape else {
                panic!("not a group")
            };
            assert_eq!(children, &vec![old]);
            assert!(matches!(d.shapes[2].shape, ShapeKind::Csg { .. }));
        }
    }

    #[test]
    fn wrap_takes_groups_and_csgs() {
        for (at, how) in [(1, Wrap::Csg), (2, Wrap::Group)] {
            let mut d = scene();
            let old = d.shapes[at].clone();
            wrap(&mut d, &sh(&[at]), how).unwrap();
            assert_eq!(shape_at(&d, &[at, 0]), Some(&old));
        }
    }

    #[test]
    fn only_shapes_can_be_wrapped() {
        for node in [
            Node::Light(0),
            Node::Camera,
            Node::Shapes,
            sh(&[9]),
            sh(&[0, 0]),
        ] {
            let mut d = scene();
            let before = d.clone();
            assert_eq!(
                wrap(&mut d, &node, Wrap::Group),
                Err("select a shape to wrap".to_string()),
                "{node:?}"
            );
            assert!(same(&d, &before));
        }
    }

    #[test]
    fn nest_moves_the_wrapped_shapes_folds_down() {
        let mut f = folds(&[sh(&[1]), sh(&[1, 0]), sh(&[1, 0, 2])]);
        nest(&mut f, &[1]);
        assert_eq!(f, folds(&[sh(&[1, 0]), sh(&[1, 0, 0]), sh(&[1, 0, 0, 2])]));
    }

    #[test]
    fn nest_leaves_other_folds() {
        let others = [sh(&[0]), sh(&[2]), sh(&[10]), sh(&[0, 1]), Node::Lights];
        let mut f = folds(&others);
        nest(&mut f, &[1]);
        assert_eq!(f, folds(&others));
    }

    #[test]
    fn wrap_keys() {
        assert_eq!(Wrap::from_key('g'), Some(Wrap::Group));
        assert_eq!(Wrap::from_key('c'), Some(Wrap::Csg));
        assert_eq!(Wrap::from_key('s'), None);
    }

    #[test]
    fn place_follows_the_selection() {
        let d = scene();
        assert_eq!(place(&d, Some(&sh(&[1]))), Place::Into(vec![1]));
        assert_eq!(place(&d, Some(&sh(&[0]))), Place::After(vec![0]));
        assert_eq!(place(&d, Some(&sh(&[1, 1]))), Place::After(vec![1, 1]));
        assert_eq!(place(&d, Some(&sh(&[2, 1]))), Place::After(vec![2]));
        assert_eq!(place(&d, Some(&sh(&[2, 0]))), Place::Into(vec![2, 0]));
        assert_eq!(
            place(&d, Some(&sh(&[2, 0, 0]))),
            Place::After(vec![2, 0, 0])
        );
        for n in [
            None,
            Some(Node::Light(0)),
            Some(Node::Camera),
            Some(Node::Shapes),
            Some(sh(&[9])),
        ] {
            assert_eq!(place(&d, n.as_ref()), Place::End, "{n:?}");
        }
    }

    #[test]
    fn place_takes_the_outermost_csg() {
        let mut d = scene();
        wrap(&mut d, &sh(&[2]), Wrap::Csg).unwrap();
        assert_eq!(place(&d, Some(&sh(&[2, 0, 1]))), Place::After(vec![2]));
    }

    #[test]
    fn a_copy_goes_right_after_its_shape() {
        let mut d = scene();
        assert_eq!(duplicate(&mut d, &sh(&[0])), Ok(sh(&[1])));
        assert_eq!(d.shapes.len(), 4);
        assert_eq!(d.shapes[1].transform, d.shapes[0].transform);
        assert_eq!(kind(&d, &[1]), ShapeKind::Sphere);
        let mut d = scene();
        assert_eq!(duplicate(&mut d, &sh(&[1, 0])), Ok(sh(&[1, 1])));
        assert_eq!(children_len(&d, &[1]), 3);
        assert_eq!(kind(&d, &[1, 1]), ShapeKind::Cube);
    }

    #[test]
    fn a_groups_copy_goes_after_it() {
        let mut d = scene();
        assert_eq!(duplicate(&mut d, &sh(&[1])), Ok(sh(&[2])));
        assert_eq!(children_len(&d, &[1]), 2);
        assert_eq!(children_len(&d, &[2]), 2);
    }

    #[test]
    fn a_csg_sides_copy_goes_after_the_csg() {
        let mut d = scene();
        assert_eq!(duplicate(&mut d, &sh(&[2, 1])), Ok(sh(&[3])));
        assert_eq!(kind(&d, &[3]), ShapeKind::Sphere);
    }

    #[test]
    fn a_lights_copy_goes_at_the_end() {
        let mut d = scene();
        assert_eq!(duplicate(&mut d, &Node::Light(0)), Ok(Node::Light(2)));
        assert_eq!(light_count(&d), 3);
    }

    #[test]
    fn only_shapes_and_lights_can_be_duplicated() {
        for node in [
            Node::Camera,
            Node::Shapes,
            Node::Lights,
            sh(&[9]),
            Node::Light(5),
        ] {
            let mut d = scene();
            let before = d.clone();
            assert_eq!(
                duplicate(&mut d, &node),
                Err("select a shape or light to duplicate".to_string()),
                "{node:?}"
            );
            assert!(same(&d, &before));
        }
    }

    #[test]
    fn flipping_red_twice_gives_it_back() {
        let once = flip_red([0.8, 0.5, 0.1]);
        assert!((once[0] - 0.2).abs() < 1e-12);
        assert_eq!(&once[1..], &[0.5, 0.1]);
        assert!((flip_red(once)[0] - 0.8).abs() < 1e-12);
        assert_eq!(flip_red([1.5, 0.0, 0.0]), [0.0, 0.0, 0.0]);
        assert_eq!(flip_red([-0.5, 0.0, 0.0]), [1.0, 0.0, 0.0]);
    }

    #[test]
    fn a_copy_without_colour_turns_cyan() {
        let mut d = scene();
        duplicate(&mut d, &sh(&[0])).unwrap();
        assert_eq!(
            d.shapes[1].material.as_ref().and_then(|m| m.color),
            Some([0.0, 1.0, 1.0])
        );
        assert!(d.shapes[0].material.is_none());
    }

    #[test]
    fn every_shape_in_a_copied_csg_is_flipped() {
        let mut d = scene();
        duplicate(&mut d, &sh(&[2])).unwrap();
        for p in [&[3, 0, 0][..], &[3, 1][..]] {
            let c = shape_at(&d, p)
                .unwrap()
                .material
                .as_ref()
                .and_then(|m| m.color);
            assert_eq!(c, Some([0.0, 1.0, 1.0]), "{p:?}");
        }
        assert!(shape_at(&d, &[3]).unwrap().material.is_none());
        assert!(shape_at(&d, &[3, 0]).unwrap().material.is_none());
    }

    #[test]
    fn a_groups_own_material_is_the_one_flipped() {
        let mut d = scene();
        d.shapes[1].material = Some(MaterialDescription {
            color: Some([1.0, 0.0, 0.0]),
            ..Default::default()
        });
        duplicate(&mut d, &sh(&[1])).unwrap();
        let color = |p: &[usize]| {
            shape_at(&d, p)
                .unwrap()
                .material
                .as_ref()
                .and_then(|m| m.color)
        };
        assert_eq!(color(&[2]), Some([0.0, 0.0, 0.0]));
        assert_eq!(color(&[2, 0]), None);
        assert_eq!(color(&[2, 1]), None);
    }

    fn folds(nodes: &[Node]) -> HashSet<Node> {
        nodes.iter().cloned().collect()
    }

    fn sh(path: &[usize]) -> Node {
        Node::Shape(path.to_vec())
    }

    #[test]
    fn deleting_a_shape_in_a_group_selects_the_next_one() {
        let mut d = scene();
        assert_eq!(delete(&mut d, &sh(&[1, 0])), Ok(sh(&[1, 0])));
        assert_eq!(children_len(&d, &[1]), 1);
        assert_eq!(kind(&d, &[1, 0]), ShapeKind::Plane);
    }

    #[test]
    fn deleting_the_last_shape_of_a_level_selects_the_previous_one() {
        let mut d = scene();
        assert_eq!(delete(&mut d, &sh(&[2])), Ok(sh(&[1])));
        assert_eq!(d.shapes.len(), 2);
    }

    #[test]
    fn deleting_an_only_child_selects_its_group() {
        let mut d = scene();
        d.shapes[1] = ShapeDescription {
            shape: ShapeKind::Group {
                children: vec![d.shapes[0].clone()],
            },
            ..d.shapes[1].clone()
        };
        assert_eq!(delete(&mut d, &sh(&[1, 0])), Ok(sh(&[1])));
        assert_eq!(children_len(&d, &[1]), 0);
        d.shapes.truncate(1);
        assert_eq!(delete(&mut d, &sh(&[0])), Ok(Node::Shapes));
        assert!(d.shapes.is_empty());
    }

    #[test]
    fn deleting_a_group_removes_its_children() {
        let mut d = scene();
        assert_eq!(delete(&mut d, &sh(&[1])), Ok(sh(&[1])));
        assert_eq!(d.shapes.len(), 2);
    }

    #[test]
    fn a_csg_child_cant_be_deleted() {
        let mut d = scene();
        let before = d.clone();
        let msg = "a CSG needs both its shapes".to_string();
        assert_eq!(can_delete(&d, &sh(&[2, 0])), Err(msg.clone()));
        assert_eq!(delete(&mut d, &sh(&[2, 0])), Err(msg));
        assert_eq!(d, before);
    }

    #[test]
    fn the_last_light_cant_be_deleted() {
        let mut d = single_light_scene();
        let before = d.clone();
        let msg = "a scene needs a light".to_string();
        assert_eq!(can_delete(&d, &Node::Light(0)), Err(msg.clone()));
        assert_eq!(delete(&mut d, &Node::Light(0)), Err(msg));
        assert_eq!(d, before);
    }

    #[test]
    fn deleting_a_light_selects_the_next_or_previous() {
        let mut d = scene();
        assert_eq!(delete(&mut d, &Node::Light(1)), Ok(Node::Light(0)));
        assert_eq!(d.lights.as_ref().unwrap().len(), 1);
        let mut d = scene();
        assert_eq!(delete(&mut d, &Node::Light(0)), Ok(Node::Light(0)));
        assert_eq!(d.lights.as_ref().unwrap().len(), 1);
    }

    #[test]
    fn heading_rows_cant_be_deleted() {
        for node in [Node::Camera, Node::Settings, Node::Lights, Node::Shapes] {
            let mut d = scene();
            let before = d.clone();
            assert!(can_delete(&d, &node).is_err(), "{node:?}");
            assert!(delete(&mut d, &node).is_err(), "{node:?}");
            assert_eq!(d, before);
        }
        let mut d = scene();
        assert!(delete(&mut d, &sh(&[9])).is_err());
    }

    #[test]
    fn a_folded_group_stays_folded_after_an_insert_before_it() {
        let mut f = folds(&[sh(&[1]), sh(&[1, 0])]);
        shift(&mut f, &[0], 1);
        assert_eq!(f, folds(&[sh(&[2]), sh(&[2, 0])]));
    }

    #[test]
    fn a_folded_group_stays_folded_after_a_delete_before_it() {
        let mut f = folds(&[sh(&[2])]);
        shift(&mut f, &[0], -1);
        assert_eq!(f, folds(&[sh(&[1])]));
    }

    #[test]
    fn deleting_a_folded_group_drops_its_folds() {
        let mut f = folds(&[sh(&[1]), sh(&[1, 0]), sh(&[2])]);
        shift(&mut f, &[1], -1);
        assert_eq!(f, folds(&[sh(&[1])]));
    }

    #[test]
    fn folds_elsewhere_dont_move() {
        let mut f = folds(&[Node::Lights, sh(&[0]), sh(&[1, 0])]);
        let before = f.clone();
        shift(&mut f, &[1, 1], 1);
        assert_eq!(f, before);
    }
}
