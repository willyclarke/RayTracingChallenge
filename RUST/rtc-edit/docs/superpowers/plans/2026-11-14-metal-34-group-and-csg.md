# Groups and CSG Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** RTC Edit wraps the selected shape in a new group or CSG (`w g` / `w c`, Scene ▸ Group / Make CSG), and gives groups, CSGs and OBJ files transform boxes and CSGs an operation box.

**Architecture:** `edit.rs` gains the pure `Wrap`, `wrap` and `nest` beside `add`/`delete`/`shift`. `fields.rs` gains `Field::Operation` and lists/sets transform boxes for groups, CSGs and OBJ files. `menu.rs` gains `Command::Wrap` and `State::can_wrap`; `main.rs` wires the `w` key, the menu message and `wrap_selected`, modelled on `add_item`.

**Tech Stack:** Rust 2024, iced 0.14, muda 0.21, rtc-rust's `SceneDescription` / `ShapeKind::{Group, Csg}` / `CsgOp`.

**Spec:** `rtc-edit/docs/superpowers/specs/2026-11-14-metal-34-group-and-csg-design.md`

## Global Constraints

- New CSG: `operation: difference`, left = the selected shape unchanged, right = exactly what `add`'s `Item::Sphere` makes (grey 0.8, `Translate([0, 1, 0])`).
- New parent: no transform (`vec![]`), material `None`, comment `None`, motion `None`.
- Refusal text: `select a shape to wrap`.
- Keys: `w` then `g` → group, `c` → CSG; status while waiting: `wrap: g group  c csg`.
- Menu: ids `wrap-group`, `wrap-csg`; labels `Group`, `Make CSG`; no key; `menu_of` `"Scene"`; after Add Light behind a separator; `ALL` 19 → 21.
- Operation box: accepts `union`/`intersection`/`difference` or `u`/`i`/`d`, any case, trimmed; shows the full word; anything else (incl. empty) is an error and the operation stays. Row label `operation`, heading `CSG`.
- No material boxes on groups, CSGs or OBJ files.
- Commands run inside `RUST/rtc-edit` (no cargo workspace). Commits: `ENHANCEMENT:`/`DOC:` prefix, `(milestone 34)`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Do not push.

## Review Focus

1. Wrapping a CSG's right side (path ending in 1): the new parent must replace `right`, not be inserted into a list — pinned by `wrap_replaces_a_csg_side`.
2. Folds after a wrap when siblings after the wrapped shape are folded: they must not move (wrap inserts no sibling) — pinned by `nest_leaves_other_folds`.
3. Typing a position into a group whose transform was hand-written with a shear: no boxes are shown, so nothing is rewritten — pinned by `a_group_whose_transform_doesnt_fit_lists_only_its_comment`.
4. `w` pressed while a box is shaded or edited: ignored, like `a` (checked by eye; key glue in `main.rs`).
5. Undo after a wrap restores the old scene. Folds are not part of `History`: like undo of an add (a known milestone 24 minor), the moved folds stay where `nest` put them. The spec's eye check 3 says "folds included"; this plan does not add fold history — if a fold looks wrong after undo in check 3, that minor gets fixed for add and wrap together in a later milestone.

---

### Task 1: `wrap` and `nest` in `edit.rs`

**Files:**
- Modify: `rtc-edit/src/edit.rs` (new items beside `add`, tests in its module)

**Interfaces:**
- Produces:
  - `pub enum Wrap { Group, Csg }` (`Debug, Clone, Copy, PartialEq, Eq`)
  - `impl Wrap { pub fn from_key(c: char) -> Option<Wrap> }`
  - `pub fn wrap(desc: &mut SceneDescription, node: &Node, how: Wrap) -> Result<Node, String>` — returns the new parent's node (same path as the wrapped shape).
  - `pub fn nest(folded: &mut HashSet<Node>, at: &[usize])`

- [ ] **Step 1: Write the failing tests** (use the module's `scene()`: shapes `[sphere, group[cube, plane], csg(difference, left: group[sphere], right: sphere)]`):

```rust
fn grey_sphere() -> ShapeDescription { /* what add(…, Item::Sphere) appends; build it by calling add on an empty scene and taking the shape */ }

#[test]
fn wrap_puts_a_top_level_shape_in_a_group() {
    let mut d = scene();
    let old = d.shapes[0].clone();
    assert_eq!(wrap(&mut d, &Node::Shape(vec![0]), Wrap::Group), Ok(Node::Shape(vec![0])));
    assert_eq!(d.shapes.len(), 3);
    let ShapeKind::Group { children } = &d.shapes[0].shape else { panic!() };
    assert_eq!(children, &vec![old]);
    assert!(d.shapes[0].transform.is_empty() && d.shapes[0].material.is_none() && d.shapes[0].comment.is_none());
}

#[test]
fn wrap_makes_a_difference_with_a_sphere_on_the_right() {
    let mut d = scene();
    let old = shape_at(&d, &[1, 0]).unwrap().clone();
    assert_eq!(wrap(&mut d, &Node::Shape(vec![1, 0]), Wrap::Csg), Ok(Node::Shape(vec![1, 0])));
    let ShapeKind::Csg { operation, left, right } = &shape_at(&d, &[1, 0]).unwrap().shape else { panic!() };
    assert_eq!(*operation, CsgOp::Difference);
    assert_eq!(**left, old);
    assert_eq!(**right, grey_sphere());
    assert_eq!(shape_at(&d, &[1]).map(|g| matches!(g.shape, ShapeKind::Group { ref children } if children.len() == 2)), Some(true));
}

#[test]
fn wrap_replaces_a_csg_side() {
    for side in [0, 1] {
        let mut d = scene();
        let old = shape_at(&d, &[2, side]).unwrap().clone();
        assert_eq!(wrap(&mut d, &Node::Shape(vec![2, side]), Wrap::Group), Ok(Node::Shape(vec![2, side])));
        let ShapeKind::Group { children } = &shape_at(&d, &[2, side]).unwrap().shape else { panic!() };
        assert_eq!(children, &vec![old]);
        assert!(matches!(d.shapes[2].shape, ShapeKind::Csg { .. }));
    }
}

#[test]
fn wrap_takes_groups_and_csgs() {
    for (at, how) in [(1, Wrap::Csg), (2, Wrap::Group)] {
        let mut d = scene();
        let old = d.shapes[at].clone();
        wrap(&mut d, &Node::Shape(vec![at]), how).unwrap();
        assert_eq!(shape_at(&d, &[at, 0]), Some(&old));
    }
}

#[test]
fn only_shapes_can_be_wrapped() {
    for node in [Node::Light(0), Node::Camera, Node::Shapes, Node::Shape(vec![9])] {
        let mut d = scene();
        let before = d.clone();
        assert_eq!(wrap(&mut d, &node, Wrap::Group), Err("select a shape to wrap".to_string()));
        assert_eq!(d, before);
    }
}

#[test]
fn nest_moves_the_wrapped_shapes_folds_down() {
    let mut f = folds(&[Node::Shape(vec![1]), Node::Shape(vec![1, 0]), Node::Shape(vec![1, 0, 2])]);
    nest(&mut f, &[1]);
    assert_eq!(f, folds(&[Node::Shape(vec![1, 0]), Node::Shape(vec![1, 0, 0]), Node::Shape(vec![1, 0, 0, 2])]));
}

#[test]
fn nest_leaves_other_folds() {
    let mut f = folds(&[Node::Shape(vec![0]), Node::Shape(vec![2]), Node::Shape(vec![10]), Node::Lights]);
    nest(&mut f, &[1]);
    assert_eq!(f, folds(&[Node::Shape(vec![0]), Node::Shape(vec![2]), Node::Shape(vec![10]), Node::Lights]));
}

#[test]
fn wrap_keys() {
    assert_eq!(Wrap::from_key('g'), Some(Wrap::Group));
    assert_eq!(Wrap::from_key('c'), Some(Wrap::Csg));
    assert_eq!(Wrap::from_key('s'), None);
}
```

(`Node::Shape(vec![10])` vs `[1]` checks a prefix test on path elements, not on digits. If `SceneDescription`/`ShapeDescription` lack `PartialEq`, compare `serde_json::to_value` of both instead.)

- [ ] **Step 2: Run them**

Run: `cargo test --lib edit`
Expected: compile errors (`Wrap`, `wrap`, `nest` missing).

- [ ] **Step 3: Implement.** Pull the sphere `add` builds into `fn new_sphere() -> ShapeDescription` and use it in both `add` and `wrap` (and in the test helper). `wrap`: `shape_at_mut(desc, path)` (None or non-shape node → the error); `std::mem::replace` the slot with the new parent built around the taken shape — this works the same at the top level, in a group, or for a CSG side because it replaces in place. `nest`: every fold `Node::Shape(p)` with `p.starts_with(at)` becomes `at ++ [0] ++ p[at.len()..]`; other nodes stay.

- [ ] **Step 4: Run them**

Run: `cargo test --lib edit`
Expected: all pass, including the existing add/delete/shift tests.

- [ ] **Step 5: Commit**

```bash
git add src/edit.rs
git commit -m "ENHANCEMENT: edit::wrap puts a shape in a new group or CSG, nest moves its folds (milestone 34)"
```

### Task 2: transform and operation boxes in `fields.rs`

**Files:**
- Modify: `rtc-edit/src/fields.rs` (`Field`, `fields`, `set`, `editable`, tests)
- Modify: `rtc-edit/src/main.rs` (`describe`: `Operation => ("CSG", "operation", None)`)

**Interfaces:**
- Produces: `Field::Operation`; `fields()` lists for group / CSG / OBJ as below; `set(desc, node, Field::Operation, text)`.

- [ ] **Step 1: Write the failing tests.** Replace `a_group_and_a_csg_list_only_a_comment_box` with the tests below (a scene with `group` (translate 1 2 3, children [cube]), `csg` (union, translate 0 1 0, left cube, right sphere), `obj` (`{"type": "obj", "file": "x.obj"}`), and a group with `[{"shear": [1,0,0,0,0,0]}]` — use the transform spelling `scene.rs` accepts):

```rust
fn trs_fields(p: [&str; 3]) -> Vec<(Field, String)> {
    let mut v: Vec<_> = (0..3).map(|a| (Position(a), p[a].to_string())).collect();
    v.extend((0..3).map(|a| (Rotation(a), "0".to_string())));
    v.extend((0..3).map(|a| (Scale(a), "1".to_string())));
    v
}

#[test]
fn a_group_lists_comment_and_transform() {
    let d = container_scene();
    let mut want = vec![(Comment, String::new())];
    want.extend(trs_fields(["1", "2", "3"]));
    assert_eq!(fields(&d, &shape(0)), want);
}

#[test]
fn a_csg_lists_comment_operation_and_transform() {
    let d = container_scene();
    let mut want = vec![(Comment, String::new()), (Operation, "union".to_string())];
    want.extend(trs_fields(["0", "1", "0"]));
    assert_eq!(fields(&d, &shape(1)), want);
}

#[test]
fn an_obj_lists_comment_and_transform() {
    let d = container_scene();
    let mut want = vec![(Comment, String::new())];
    want.extend(trs_fields(["0", "0", "0"]));
    assert_eq!(fields(&d, &shape(2)), want);
}

#[test]
fn a_group_whose_transform_doesnt_fit_lists_only_its_comment() {
    assert_eq!(fields(&container_scene(), &shape(3)), vec![(Comment, String::new())]);
}

#[test]
fn typing_an_operation_sets_it() {
    let mut d = container_scene();
    for (text, want) in [("intersection", CsgOp::Intersection), ("Union", CsgOp::Union), (" d ", CsgOp::Difference), ("I", CsgOp::Intersection)] {
        set(&mut d, &shape(1), Operation, text).unwrap();
        assert!(matches!(d.shapes[1].shape, ShapeKind::Csg { operation, .. } if operation == want), "{text}");
    }
}

#[test]
fn a_bad_operation_is_refused_and_kept() {
    let mut d = container_scene();
    for text in ["xor", "", "un"] {
        assert!(set(&mut d, &shape(1), Operation, text).is_err(), "{text}");
        assert!(matches!(d.shapes[1].shape, ShapeKind::Csg { operation: CsgOp::Union, .. }));
    }
    assert!(set(&mut d, &shape(0), Operation, "union").is_err());
}

#[test]
fn typing_a_group_position_moves_the_group() {
    let mut d = container_scene();
    set(&mut d, &shape(0), Position(0), "5").unwrap();
    assert_eq!(Trs::from_ops(&d.shapes[0].transform).unwrap().translate, [5.0, 2.0, 3.0]);
    assert!(set(&mut d, &shape(0), Color(0), "0.5").is_err());
}
```

(`"un"` is refused: only the full word or its single first letter counts. OBJ with a missing file is fine — `fields`/`set` never load it.)

- [ ] **Step 2: Run them**

Run: `cargo test --lib fields`
Expected: compile error (`Operation` missing).

- [ ] **Step 3: Implement.**
  - `Field::Operation` after `Comment`.
  - `fn transformable(shape) -> bool`: Group, Csg or Obj. In `fields`, after the comment: `editable` → `shape_fields` as now; `transformable` → for Csg `(Operation, op_name(operation))`, then the TRS boxes only (factor the TRS loop out of `shape_fields` into `fn trs_fields(&[TransformOp]) -> Vec<(Field, String)>` and use it in both). The non-string-comment early return follows the same split.
  - In `set`, before `parse(text)`: `Field::Operation` on a CSG → `parse_operation(text)` (`u|union`, `i|intersection`, `d|difference`, lowercase, trimmed; else `Err(format!("not union, intersection or difference: {}", text.trim()))`); on anything else `Err(no_such(field))`.
  - `set`'s shape arm: accept `editable || transformable`; for a transformable shape only `Position/Rotation/Scale` go through (`set_shape`'s TRS arm); other fields → `Err(no_such(field))`.
  - `main.rs` `describe`: `Operation => ("CSG", "operation", None)`.

- [ ] **Step 4: Run them**

Run: `cargo test && cargo clippy --all-targets -- -D warnings`
Expected: all pass; no warnings.

- [ ] **Step 5: Commit**

```bash
git add src/fields.rs src/main.rs
git commit -m "ENHANCEMENT: groups, CSGs and OBJ files get transform boxes, a CSG an operation box (milestone 34)"
```

### Task 3: commands, keys, the editor, README

**Files:**
- Modify: `rtc-edit/src/menu.rs` (`Command`, `ALL`, `id`, `label`, `key`, `menu_of`, `enabled`, `State`, `Menus::new`, tests)
- Modify: `rtc-edit/src/main.rs` (`menu_state`, `Message`, `menu_message`, `key`, `handle`, the dropped-wait status clear, new `wrap_selected`)
- Modify: `rtc-edit/src/help.rs` (the hand-written Tree keys)
- Modify: `rtc-edit/README.md`

**Interfaces:**
- Consumes: `edit::{Wrap, wrap, nest}` (Task 1).
- Produces: `Command::Wrap(Wrap)`, `State { …, can_wrap: bool }`, `Message::Wrap(Wrap)`.

- [ ] **Step 1: Write the failing tests** in `menu.rs`:

```rust
#[test]
fn wrap_commands_are_scene_items() {
    for (w, id_, label_) in [(Wrap::Group, "wrap-group", "Group"), (Wrap::Csg, "wrap-csg", "Make CSG")] {
        let c = Command::Wrap(w);
        assert_eq!(id(c), id_);
        assert_eq!(command(id_), Some(c));
        assert_eq!(label(c), label_);
        assert_eq!(key(c), None);
        assert_eq!(menu_of(c), "Scene");
    }
    let at = ALL.iter().position(|&c| c == Command::Add(Item::Light)).unwrap();
    assert_eq!(ALL[at + 1..at + 3], [Command::Wrap(Wrap::Group), Command::Wrap(Wrap::Csg)]);
}

#[test]
fn wrapping_needs_a_shape() {
    let mut s = State::default();   // or the tests' existing State builder
    assert!(!enabled(Command::Wrap(Wrap::Group), &s));
    s.can_wrap = true;
    assert!(enabled(Command::Wrap(Wrap::Csg), &s));
}
```

Update any test that counts `ALL` (19 → 21) or lists the Scene menu.

- [ ] **Step 2: Run them**

Run: `cargo test --lib menu`
Expected: compile error (`Command::Wrap` missing).

- [ ] **Step 3: Implement `menu.rs`** per the Global Constraints; in `Menus::new` the Scene submenu gets a `PredefinedMenuItem::separator()` then the two items after Add Light. `State` gains `/// A shape is selected and no box is shaded or edited.` `pub can_wrap: bool`.

- [ ] **Step 4: Run them**

Run: `cargo test --lib`
Expected: all pass (the help page's `every_menu_command_appears_once` covers the new entries).

- [ ] **Step 5: Wire `main.rs`.**
  - `menu_state`: `can_wrap: self.left.is_none() && self.editing.is_none() && matches!(&self.selected, Some(Node::Shape(p)) if shape_at(&self.desc, p).is_some())`.
  - `Message::Wrap(Wrap)`; `menu_message`: `Command::Wrap(w) => Message::Wrap(w)`; `handle`: `Message::Wrap(w) => e.wrap_selected(w)`.
  - `key`: pending `Some('w')` → `Wrap::from_key(c)` → `wrap_selected`, else `status.clear()`. First key: `'w'` under the same guard as `'a' | 'd'` sets `pending = Some('w')` and status `wrap: g group  c csg`. The dropped-wait clear in `handle` becomes `if waiting == 'a' || waiting == 'w'`.
  - `fn wrap_selected(&mut self, how: Wrap)`: like `add_item` — `before = desc.clone()`; `edit::wrap(&mut self.desc, &node, how)`; `Ok(parent)` → `history.record(&before, Group::Once, &format!("{} {}", if Group {"group"} else {"make CSG of"}, item_name))`, `if let Node::Shape(p) = &parent { edit::nest(&mut self.folded, p) }`, unfold `ancestors(&parent)` and `parent` itself, `select(parent)`, `status.clear()`, `unsaved = unloaded = true`; `Err(e)` → `status = e`. No selection → `status = "select a shape to wrap"`.

- [ ] **Step 6: Whole crate**

Run: `cargo test && cargo clippy --all-targets -- -D warnings`
Expected: all pass; no warnings.

- [ ] **Step 6b: Help page's Tree keys (`help.rs`, hand-written).** Test first, in `help.rs`'s tests:

```rust
#[test]
fn the_tree_lists_the_wrap_keys() {
    let tree = sections().into_iter().flat_map(|s| s.groups).find(|g| g.title == "Tree").unwrap();
    let wrap = tree.entries.iter().find(|e| e.chips.first() == Some(&Chip::Key("w"))).unwrap();
    assert_eq!(wrap.chips, [Chip::Key("w"), Chip::Word("then"), Chip::Key("g"), Chip::Key("c")]);
    assert_eq!(wrap.text, "put the selected shape in a new group or CSG");
}
```

Run `cargo test --lib help` (FAIL: no `w` entry), then add `entry(&[K("w"), W("then"), K("g"), K("c")], "put the selected shape in a new group or CSG")` after the `d d` entry; run again (PASS). Adapt field access (`groups`, `entries`, `chips`, `text`) to `help.rs`'s actual types.

- [ ] **Step 7: README.** Milestone 34 done (`groups and CSGs: wrap a shape, edit their transform and operation`); Scene menu rows `Group` (`w g`: put the selected shape in a new group) and `Make CSG` (`w c`: make it the left side of a new difference with a sphere on the right); the tree keys line gains `w g` / `w c`; the boxes paragraph: groups, CSGs and OBJ files have position, rotation and scale; a CSG has `operation` (`union`, `intersection`, `difference`, or `u`, `i`, `d`).

- [ ] **Step 8: Commit**

```bash
git add src/menu.rs src/main.rs src/help.rs README.md
git commit -m "ENHANCEMENT: w g / w c and Scene ▸ Group / Make CSG wrap the selected shape (milestone 34)"
```

- [ ] **Step 9: Install for the eye check**

Run: `cd .. && cargo xtask bundle --install`
Expected: `installed …/Applications/RTC Edit.app`. Then hand the user the spec's five checks by eye, plus 6: Help ▸ RTC Edit Help lists Group and Make CSG under Scene and `w then g c` under Tree.
