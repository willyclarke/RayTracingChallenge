# Milestone 34: groups and CSG in the editor

Branch `metal/34-group-and-csg`, merged into develop with `--no-ff` when
done. Milestone 33 added `.rtc` files opened from Finder; after 34 come
the viewer's samples and traversal, and File ▸ Import Scene…, which
builds on groups.

## Goal

The scene format has groups and CSG (the book's chapters 14 and 16), and
the editor shows them, but it can't make one, and it can't move a group
or change a CSG's operation: they get only a `comment` box. The editor
should make both, so that

- several shapes can be treated as one object: put in a group, then moved,
  rotated and scaled together;
- CSG solids (a die, a lens) can be built in the editor: wrap a shape in a
  CSG, choose the operation, edit the other side.

Success:
- With a shape selected, `w g` (or Scene ▸ Group) puts it in a new group,
  and `w c` (or Scene ▸ Make CSG) makes it the left side of a new CSG with
  a sphere on the right; nothing moves in the viewer until you edit.
- A group, a CSG and an OBJ file have position, rotation and scale boxes;
  a CSG also has an operation box.
- A wrap is one undo step, and the scene saves and reloads as it shows.

## Out of scope

- Ungrouping, and moving existing shapes into or out of a group (a later
  milestone, alongside File ▸ Import Scene…).
- Adding an empty group or a ready-made CSG next to the selection: wrapping
  covers both aims, and an empty group adds little since new shapes
  already go into a selected group.
- Material boxes on a group or CSG: the scene loader ignores their
  material.
- Radio buttons or a cycling key for the operation; Cmd keys for Group or
  Make CSG.

## Decisions

- Groups and CSGs are made by **wrapping the selected shape**.
- A new CSG is a **difference** whose left side is the selected shape and
  whose right side is the shape Add Sphere makes: grey, at (0, 1, 0). On a
  cube added where Add Cube puts it, only the corners are left.
- The operation is a **typed box**: `union`, `intersection`,
  `difference`, or `u`, `i`, `d`; case and surrounding spaces ignored.
- Keys: **`w`** then **`g`** (group) or **`c`** (CSG), like `a` and `d`.
- Menu: **Group** and **Make CSG** in the Scene menu after Add Light,
  behind a separator, with no Cmd key.
- Wrapping lives in `edit.rs` beside `add` and `delete`.

## Design

### Wrapping (`edit.rs`)

```rust
/// What `w` wraps the selected shape in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Wrap { Group, Csg }

impl Wrap {
    /// The wrap a key after `w` names: `g` group, `c` CSG.
    pub fn from_key(c: char) -> Option<Wrap>;
}

/// Put the shape at `node` inside a new group, or make it the left side of
/// a new difference CSG whose right side is Add Sphere's sphere. The new
/// parent, with no transform, material or comment, takes the shape's place
/// (at the top level, in a group, or as a CSG's left or right side), so
/// nothing moves. Returns the new parent's node. Anything but a shape:
/// Err("select a shape to wrap").
pub fn wrap(desc: &mut SceneDescription, node: &Node, how: Wrap) -> Result<Node, String>;

/// After wrapping the shape at `at`: the folds of that shape and of what is
/// inside it move one level down, under `at` + [0]. Other folds stay.
pub fn nest(folded: &mut HashSet<Node>, at: &[usize]);
```

Any shape can be wrapped: plain shapes, groups, CSGs, OBJ files, at any
depth. The sphere comes from the same code as `add`'s `Item::Sphere`.

### Boxes (`fields.rs`)

- Group: `comment`, then `Position(0..3)`, `Rotation(0..3)`,
  `Scale(0..3)`, read and written through `trs.rs` as for shapes.
- CSG: `comment`, `Field::Operation` (new), then position, rotation and
  scale.
- OBJ: `comment`, then position, rotation and scale.
- A transform that doesn't fit position/rotation/scale shows no transform
  boxes, as for shapes; no material boxes on any of the three.
- `Field::Operation` shows `union`, `intersection` or `difference`. Typing
  the word or its first letter, in any case, with spaces around, sets it;
  leaving the box shows the full word. Anything else (`xor`, empty) turns
  the box red and the scene keeps the last good operation.
- The operation box sits on its own row, labelled `operation`, above the
  transform rows; no new widget.

### Menu (`menu.rs`)

- `Command::Wrap(Wrap)`; ids `wrap-group`, `wrap-csg`; labels `Group`,
  `Make CSG`; no key; `menu_of` is `"Scene"`.
- `ALL` gains both after `Add(Light)` (19 → 21), so the help page lists
  them.
- The Scene menu: the Add items, a separator, Group, Make CSG.
- `State` gains `can_wrap`: a shape is selected and no box is shaded or
  edited (as `can_delete`). `enabled(Wrap(_))` is `can_wrap`.

### Editor (`main.rs`)

- `Message::Wrap(Wrap)`; `menu_message` maps `Command::Wrap(w)` to it.
- `key`: `w` (no box edited or shaded) sets `pending = Some('w')` and the
  status `wrap: g group  c csg`. After `w`, `Wrap::from_key(c)` wraps; any
  other key clears the status. A dropped `w` wait clears the status as a
  dropped `a` wait does.
- `wrap_selected(how)`, like `add_item`: open the undo step, `edit::wrap`;
  on success `nest` the folds, select the new parent, unfold it and its
  ancestors, mark unsaved, send the scene to the viewer; on error the
  message goes to the status line and nothing changes.

## Testing

`edit.rs`:
- Wrapping a top-level shape, a shape in a group, a CSG's left side and a
  CSG's right side, each in a group and in a CSG: the new parent is at the
  shape's old place and holds the shape unchanged (transform included).
- Wrapping a group and wrapping a CSG.
- The new CSG is a difference with Add Sphere's sphere on the right.
- A light, the camera and the Shapes heading: `Err("select a shape to
  wrap")`, scene unchanged.
- `nest`: folds at and inside `at` gain a level; folds elsewhere, and
  siblings after `at`, stay.
- `Wrap::from_key`: `g`, `c`, and none for others.

`fields.rs`:
- A group lists comment, position, rotation, scale; a CSG comment,
  operation, position, rotation, scale; an OBJ comment, position,
  rotation, scale.
- The operation box sets `union` from `union`, `intersection` from
  `Intersection`, `difference` from ` d `; `xor` and an empty box are
  rejected and the operation stays.
- Typing a group's position writes its transform.
- A group whose transform doesn't fit lists only its comment.

`menu.rs`:
- `wrap-group` and `wrap-csg` map back; labels; no keys; `"Scene"`.
- Both greyed without `can_wrap`, enabled with it.
- The help page lists Group and Make CSG once each (the existing
  every-command test).

Checked by eye:
1. Add a cube, `w c`: only the corners are left in the viewer; type `i` in
   the operation box: just the sphere (it sits inside the cube); scale the
   sphere to 1.5: a rounded cube. Leaving the box shows `intersection`.
2. Select a shape, `w g`: it is in a group; change the group's position:
   everything in it moves.
3. Undo after a wrap brings the old tree back, folds included.
4. A die: cube, `w c`, sphere scaled to 1.5, `intersection`, then `w c`
   again and make the new sphere a small pip on a face.
5. Save, reopen: the same scene.

## Docs

rtc-edit's README: milestone 34 done; Group and Make CSG rows in the menu
table; `w g` / `w c` with the tree keys; groups, CSGs and OBJ files have
transform boxes and a CSG an operation box. The help page needs nothing.
