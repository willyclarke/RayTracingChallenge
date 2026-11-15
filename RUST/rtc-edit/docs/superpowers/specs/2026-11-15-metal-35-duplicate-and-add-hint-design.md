# Milestone 35: Duplicate, and where `a` adds

Branch `metal/35-duplicate-and-add-hint`, merged into develop with `--no-ff`
when done. Raised while checking milestone 34: after the first pip of a die
it wasn't clear how to add the next, and every new pip starts as a big
sphere at (0, 1, 0).

## Goal

Building something with many similar shapes (a die's pips, studs, a row)
should be quick, and the keyboard should make the next step clear:

- before choosing a shape after `a`, the status line says where it will go;
- one command copies the selected shape or light, so a pip made once is
  copied and only its position edited.

Success:
- With a group selected, `a` shows `add into group — pips: s sphere …`.
- `y y` or Cmd-D on a pip puts a copy, red flipped, exactly on top of it,
  selected; `y y` on the copy gives back the original colour.
- One duplicate is one undo step.

## Out of scope

- Moving shapes into or out of groups (with File ▸ Import Scene…, later).
- Offsetting the copy in space; flipping a pattern's colours.
- A hint in the Scene menu's Add items (menu labels are fixed).
- Duplicating the camera, settings or headings.

## Decisions

- Keys: `y y` in the tree (like `d d`), and Edit ▸ **Duplicate** on
  **Cmd-D**.
- The copy goes right after the original in its group or the scene; a
  CSG side's copy goes after the CSG (the outermost, as `add`); a light's
  copy at the end of the lights.
- The copy sits exactly where the original is; its red is flipped,
  `1 − red` with red clamped to 0..1, on every shape in the copy (a group
  or CSG has its descendants flipped; its own material is ignored by the
  loader). No colour counts as white `[1, 1, 1]`. Lights aren't flipped.
- The hint after `a` names the place with the tree row's label (comment
  included): `add into <label>`, `add after <label>`, `add at the end`.

## Design

### `edit.rs`

```rust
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

pub fn place(desc: &SceneDescription, selected: Option<&Node>) -> Place;

/// Copy the shape or light at `node`; returns the copy's node. A shape's
/// copy goes where `place` says for the original (but `After` the original
/// itself when it is a group: a copy, not a child), with red flipped on
/// every shape in it; a light's at the end of the lights. Anything else:
/// Err("select a shape or light to duplicate").
pub fn duplicate(desc: &mut SceneDescription, node: &Node) -> Result<Node, String>;

/// `color` with red flipped: 1 − red, red clamped to 0..1.
fn flip_red(color: [f64; 3]) -> [f64; 3];
```

`add` uses `place` instead of working the place out itself; where shapes
go doesn't change.

### Commands (`menu.rs`, `help.rs`)

- `Command::Duplicate`: id `duplicate`, label `Duplicate`, key Cmd-D,
  menu "Edit" after Delete. `ALL` 21 → 22.
- `State::can_duplicate`: an item is selected that `duplicate` accepts and
  no box is shaded or edited (as `can_delete`).
- The help page's Tree keys gain `y y` — "duplicate the selected shape or
  light"; `y` is already in `PLAIN_KEYS`, which the test checks.

### Editor (`main.rs`)

- `Message::Duplicate`; `menu_message` maps it.
- `key`: `y` (no box shaded or edited, something selected) starts a wait;
  a second `y` duplicates, any other key cancels (as `d d`).
- `duplicate_selected()`, like `add_item`: record one undo step
  (`duplicate <item>`), `edit::duplicate`, `shift` the folds for the new
  node, and if the original was folded, fold the copy too; unfold the
  copy's ancestors, select it, mark unsaved, status `duplicated <item>`.
  On error the message goes to the status line.
- The `a` status: `add into <label>: s sphere  c cube  p plane  y cylinder
  o cone  l light`, `add after <label>: …`, `add at the end: …`, from
  `edit::place` and the selected place's tree row label.

## Testing

`edit.rs`:
- `place`: a group → `Into`; a top-level shape and a shape in a group →
  `After` at its path; a CSG's side and a nested CSG's side → `After` the
  outermost CSG; nothing, a light, the camera → `End`. Existing `add`
  tests unchanged.
- `duplicate`: a top-level shape's copy right after it; a shape in a
  group, in that group; a CSG side's copy after the CSG; a group's copy
  after the group, not inside; a light's copy at the end of the lights; the
  camera and headings refused, scene unchanged; the copy's transform equals
  the original's.
- `flip_red`: 0.8 → 0.2 → 0.8; 1.5 → 0; a shape without colour gets
  `[0, 1, 1]`; every shape inside a copied group or CSG flipped.

`menu.rs` / `help.rs`: Duplicate's id, label, Cmd-D, "Edit"; greyed
without `can_duplicate`; `y y` listed under Tree.

Checked by eye:
1. Select a pip, `y y`: a copy in another colour on top of it, selected;
   change its position; `y y` on the copy gives the original colour.
2. Select the pips' group, `a`: the status says `add into group — …`.
3. Cmd-D does the same as `y y` and is greyed while a box is edited.
4. Undo after a duplicate removes the copy.

## Docs

rtc-edit's README: Duplicate (Cmd-D) in the Edit menu table, `y y` in the
keys table, a paragraph on Duplicate (place, red flip, back again), and
that `a` names where the shape will go.
