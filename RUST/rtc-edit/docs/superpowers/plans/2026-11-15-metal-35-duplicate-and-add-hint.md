# Duplicate and Add Hint Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Edit ▸ Duplicate (Cmd-D, `y y`) copies the selected shape or light in place with its red flipped, and the status line after `a` names where the new shape will go.

**Architecture:** `edit.rs` gains the pure `Place`/`place` (which `add` now uses), `duplicate` and `flip_red`. `menu.rs` gains `Command::Duplicate` and `State::can_duplicate`; `help.rs` lists `y y`; `main.rs` wires the key, the menu message, `duplicate_selected` and the new `a` status text.

**Tech Stack:** Rust 2024, iced 0.14, muda 0.21, rtc-rust `SceneDescription`.

**Spec:** `rtc-edit/docs/superpowers/specs/2026-11-15-metal-35-duplicate-and-add-hint-design.md`

## Global Constraints

- Flip: `red' = 1 − clamp(red, 0, 1)`; a shape with no material or no colour counts as `[1, 1, 1]` and gets `[0, 1, 1]`; every shape in a copied group/CSG is flipped; lights are not.
- Refusal: `select a shape or light to duplicate`.
- Menu: id `duplicate`, label `Duplicate`, key Cmd-D (`Code::KeyD`), menu "Edit" after Delete; `ALL` 21 → 22.
- Status texts: `duplicated <item>`; `add into <label>: s sphere  c cube  p plane  y cylinder  o cone  l light`, `add after <label>: …`, `add at the end: …` (`<label>` = the tree row's full label, comment included; `<item>` = `item_name`, as other undo/status texts).
- Help Tree entry: `y y` — `duplicate the selected shape or light`.
- Commands run inside `RUST/rtc-edit`. Commits: `ENHANCEMENT:`/`FIX:`/`DOC:`, `(milestone 35)`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Do not push.

## Review Focus

1. Duplicating a group: the copy must go after the group, not into it (`place` says `Into` for a group) — pinned by `a_groups_copy_goes_after_it`.
2. A shape without a material (`material: None`): the copy must get a material with color `[0, 1, 1]` and no other fields changed — pinned by `a_copy_without_colour_turns_cyan`.
3. Folds after a duplicate: later siblings' folds shift by one (as add); a folded original gives a folded copy (checked by eye; glue in `main.rs`).
4. `y` then a non-`y` key: cancels like `d` then a non-`d` (checked by eye).
5. The `a` hint and `add` disagreeing: impossible by construction because `add` calls `place` — pinned by the existing `add` tests still passing.

---

### Task 1: `place`, `duplicate`, `flip_red` in `edit.rs`

**Files:**
- Modify: `rtc-edit/src/edit.rs`

**Interfaces:**
- Produces: `pub enum Place { Into(Vec<usize>), After(Vec<usize>), End }` (`Debug, Clone, PartialEq, Eq`); `pub fn place(desc: &SceneDescription, selected: Option<&Node>) -> Place`; `pub fn duplicate(desc: &mut SceneDescription, node: &Node) -> Result<Node, String>`.

- [ ] **Step 1: Write the failing tests** (module `scene()`: shapes `[sphere, group[cube, plane], csg(difference, left: group[sphere], right: sphere)]`, two lights):

```rust
#[test]
fn place_follows_the_selection() {
    let d = scene();
    assert_eq!(place(&d, Some(&sh(&[1]))), Place::Into(vec![1]));
    assert_eq!(place(&d, Some(&sh(&[0]))), Place::After(vec![0]));
    assert_eq!(place(&d, Some(&sh(&[1, 1]))), Place::After(vec![1, 1]));
    assert_eq!(place(&d, Some(&sh(&[2, 1]))), Place::After(vec![2]));
    assert_eq!(place(&d, Some(&sh(&[2, 0]))), Place::Into(vec![2, 0])); // a group as a CSG side is still a group
    assert_eq!(place(&d, Some(&sh(&[2, 0, 0]))), Place::After(vec![2, 0, 0])); // a shape in that group
    for n in [None, Some(Node::Light(0)), Some(Node::Camera), Some(Node::Shapes)] {
        assert_eq!(place(&d, n.as_ref()), Place::End);
    }
}

#[test]
fn place_takes_the_outermost_csg() {
    let mut d = scene();
    wrap(&mut d, &sh(&[2]), Wrap::Csg).unwrap(); // csg[2] = csg(csg(...), sphere)
    assert_eq!(place(&d, Some(&sh(&[2, 0, 1]))), Place::After(vec![2]));
}

#[test]
fn a_copy_goes_right_after_its_shape() {
    let mut d = scene();
    assert_eq!(duplicate(&mut d, &sh(&[0])), Ok(sh(&[1])));
    assert_eq!(d.shapes.len(), 4);
    assert_eq!(d.shapes[1].transform, d.shapes[0].transform);
    let mut d = scene();
    assert_eq!(duplicate(&mut d, &sh(&[1, 0])), Ok(sh(&[1, 1])));
    assert_eq!(children_len(&d, &[1]), 3);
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
}

#[test]
fn only_shapes_and_lights_can_be_duplicated() {
    for node in [Node::Camera, Node::Shapes, Node::Lights, sh(&[9])] {
        let mut d = scene();
        let before = d.clone();
        assert_eq!(duplicate(&mut d, &node), Err("select a shape or light to duplicate".to_string()));
        assert!(same(&d, &before));
    }
}

#[test]
fn flipping_red_twice_gives_it_back() {
    assert_eq!(flip_red([0.8, 0.5, 0.1]), [1.0 - 0.8, 0.5, 0.1]);
    assert_eq!(flip_red(flip_red([0.8, 0.5, 0.1]))[0], 0.8);   // compare with an epsilon if needed
    assert_eq!(flip_red([1.5, 0.0, 0.0]), [0.0, 0.0, 0.0]);
}

#[test]
fn a_copy_without_colour_turns_cyan() {
    let mut d = scene(); // shapes[0] is a sphere with no material
    duplicate(&mut d, &sh(&[0])).unwrap();
    assert_eq!(d.shapes[1].material.as_ref().and_then(|m| m.color), Some([0.0, 1.0, 1.0]));
    assert!(d.shapes[0].material.is_none());
}

#[test]
fn every_shape_in_a_copied_group_is_flipped() {
    let mut d = scene();
    duplicate(&mut d, &sh(&[2])).unwrap();   // the CSG: left group[sphere], right sphere
    for p in [[3, 0, 0], [3, 1]] {
        let c = shape_at(&d, &p[..p.len()]).unwrap().material.as_ref().and_then(|m| m.color);
        assert_eq!(c, Some([0.0, 1.0, 1.0]), "{p:?}");
    }
}
```

(The rule: a selected group → `Into` itself; else climb out of CSG parents; then `After` that path.)

- [ ] **Step 2: Run them**

Run: `cargo test --lib edit`
Expected: compile errors (`Place`, `place`, `duplicate`, `flip_red` missing).

- [ ] **Step 3: Implement.** `place`: no/invalid/non-shape selection → `End`; a group → `Into(path)`; else pop while the parent is a CSG (as `add` does today) → `After(path)`. Rewrite `add`'s shape branch to match on `place` (`Into` → push to the group's children; `After(p)` → insert at `p.last()+1` in `p`'s parent list; `End` → push to `desc.shapes`), returning the same nodes as before. `duplicate`: light → clone, push to lights (normalising `light`/`lights` as `add` does); shape → clone the subtree, flip red on every shape in it (a recursive walk over `Group.children` and `Csg.left/right`; set `material.get_or_insert_default().color = Some(flip_red(color.unwrap_or([1.0; 3])))` on non-group, non-CSG shapes), then insert at `After(path)` where `path` is the original's own path for a group and `place`'s `After` otherwise (`place` never says `End` or `Into` for a non-group shape).

- [ ] **Step 4: Run them**

Run: `cargo test --lib edit`
Expected: all pass, the existing `add` tests included.

- [ ] **Step 5: Commit**

```bash
git add src/edit.rs
git commit -m "ENHANCEMENT: edit::place says where add goes; edit::duplicate copies a shape or light with red flipped (milestone 35)"
```

### Task 2: Duplicate command, `y y`, the `a` hint, README

**Files:**
- Modify: `rtc-edit/src/menu.rs`, `rtc-edit/src/help.rs`, `rtc-edit/src/main.rs`, `rtc-edit/README.md`

**Interfaces:**
- Consumes: `edit::{Place, place, duplicate}` (Task 1).
- Produces: `Command::Duplicate`, `State::can_duplicate`, `Message::Duplicate`.

- [ ] **Step 1: Write the failing tests.** `menu.rs`:

```rust
#[test]
fn duplicate_is_an_edit_item_on_cmd_d() {
    assert_eq!(id(Command::Duplicate), "duplicate");
    assert_eq!(command("duplicate"), Some(Command::Duplicate));
    assert_eq!(label(Command::Duplicate), "Duplicate");
    assert_eq!(key(Command::Duplicate), Some((Modifiers::META, Code::KeyD)));
    assert_eq!(menu_of(Command::Duplicate), "Edit");
    let at = ALL.iter().position(|&c| c == Command::Delete).unwrap();
    assert_eq!(ALL[at + 1], Command::Duplicate);
    let mut s = State::default();
    assert!(!enabled(Command::Duplicate, &s));
    s.can_duplicate = true;
    assert!(enabled(Command::Duplicate, &s));
}
```

`help.rs`: `the_tree_lists_the_duplicate_keys` — the Tree entry whose chips are `[Key("y"), Key("y")]` has text `duplicate the selected shape or light`.

- [ ] **Step 2: Run them**

Run: `cargo test --lib`
Expected: compile errors / the help test failing.

- [ ] **Step 3: Implement `menu.rs` and `help.rs`** per the Global Constraints (Edit submenu: Undo, Redo, Delete, Duplicate).

- [ ] **Step 4: Run them**

Run: `cargo test --lib`
Expected: all pass (`every_menu_command_appears_once`, `every_letter_the_help_names_reaches_the_editor` included).

- [ ] **Step 5: Wire `main.rs`.**
  - `menu_state`: `can_duplicate` = no box shaded/edited and the selection is a `Node::Shape` or `Node::Light`.
  - `Message::Duplicate`; `menu_message`; `handle` → `e.duplicate_selected()`.
  - `key`: pending `Some('y')` → second `y` duplicates, else clear; first `y` joins `'a' | 'd' | 'w'` and sets `pending = Some('y')` when something is selected (as `d`).
  - `duplicate_selected()`: as `add_item`; label `duplicate <item_name>`; after `edit::duplicate` → `Ok(copy)`: `shift(&mut folded, path, 1)` for a shape copy, then if the original node is in `folded`, insert the copy; unfold the copy's ancestors; select; status `duplicated <item_name>`; unsaved/unloaded. `Err(e)` → status.
  - The `a` status: `fn add_hint(&self) -> String` using `edit::place(&self.desc, self.selected.as_ref())` and the full row label from `rows(&self.desc, &HashSet::new())` for the place's path (`Into(p)`/`After(p)` → that row's label).

- [ ] **Step 6: Whole crate**

Run: `cargo test && cargo clippy --all-targets -- -D warnings`
Expected: all pass; no warnings.

- [ ] **Step 7: README.** Edit menu row `Duplicate | Cmd-D | copy the selected shape or light in place, red flipped`; keys row `tree | y y | duplicate the selected shape or light`; in "Adding and deleting": `a` names where the shape will go; a Duplicate paragraph (after the original, after its CSG for a side, lights at the end; the copy sits on top with red flipped `1 − red`, so duplicating the copy gives the colour back; shapes without colour turn cyan).

- [ ] **Step 8: Commit**

```bash
git add src/menu.rs src/help.rs src/main.rs README.md
git commit -m "ENHANCEMENT: Edit ▸ Duplicate (Cmd-D, y y), and a names where the new shape goes (milestone 35)"
```

- [ ] **Step 9: Install for the eye check**

Run: `cd .. && cargo xtask bundle --install`
Expected: installed. Hand the user the spec's four checks by eye.
