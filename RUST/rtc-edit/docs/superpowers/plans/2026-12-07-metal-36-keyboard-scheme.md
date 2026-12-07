# Keyboard Scheme Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** RTC Edit's keys become one Mac scheme: every keyed command on a menu Cmd key, the tree and boxes on arrows/Enter/Tab/Esc/⌫, and no plain letter keys.

**Architecture:** `menu.rs` gains the ⌥⌘ add keys, ⌘G and ⌥⌘G. A new pure `keys.rs` decides what a key does on a shaded box. `main.rs` loses the letter whitelist, the second-key waits and `letter()`, routes any typed character and ⌫ to the shaded box through `keys::shaded_key`, and shows the add hint under the tree. `help.rs` shows the new map, with a test that the editor's sections hold no plain letters.

**Tech Stack:** Rust 2024, iced 0.14 (`widget::tooltip`), muda 0.21 (`Modifiers::META | Modifiers::ALT`).

**Spec:** `rtc-edit/docs/superpowers/specs/2026-12-07-metal-36-keyboard-scheme-design.md`

## Global Constraints

- Keys: Add Sphere ⌥⌘S, Cube ⌥⌘C, Plane ⌥⌘P, Cylinder ⌥⌘Y, Cone ⌥⌘O, Light ⌥⌘L; Group ⌘G; Make CSG ⌥⌘G. All others unchanged.
- No plain letter key does anything in the editor with no box being edited.
- Shaded box: a typed character → edit with the text replaced by it; ⌫ → empty (if the box may be empty); Esc → reset a red box and stay shaded, else back to the tree; Enter → edit, cursor at the end; arrows → move.
- Add hint under the tree: `new shapes go into <label>`, `new shapes go after <label>`, `new shapes go at the end` (label = full tree row label); the same text as the + buttons' tooltip.
- The viewer is unchanged.
- Commands run inside `RUST/rtc-edit`. Commits `ENHANCEMENT:`/`FIX:`/`DOC:`, `(milestone 36)`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Do not push.

## Deviation from the spec

- `shaded_key` takes `(key, red)`, not `(key, red, emptiable)`: emptying already goes through `set_remembering`, which refuses a box that needs a value and leaves it unchanged (today's `x` path), so the decision needs no extra flag.

## Review Focus

1. A typed character with Shift (`-`, `E` in `1e-3`, `.`): must start editing like any character; only Cmd/Ctrl/⌥ combinations are not typing — pinned by `typing_with_shift_still_types` in `key_message`'s pure part.
2. ⌫ in the tree with no box shaded: must do nothing (⌘⌫ is Delete through the menu) — pinned by `shaded_key` returning nothing when there is no shaded box (glue) and checked by eye 4.
3. Typing while a box is being edited: the text box takes it (event `Captured`), never the shaded-box path — the existing `ignored` guard; checked by eye 3.
4. Esc twice on a red shaded box: first restores, second goes to the tree — pinned by `escape_on_a_red_box_resets_first`.
5. A focused text box and ⌥⌘ add keys: the menu adds the shape; the box keeps its text — checked by eye 1.

---

### Task 1: the new menu keys

**Files:**
- Modify: `rtc-edit/src/menu.rs` (`key`, tests)
- Modify: `rtc-edit/src/help.rs` (key-name table)

**Interfaces:**
- Produces: `key(Command::Add(_))`, `key(Command::Wrap(_))` as in Global Constraints.

- [ ] **Step 1: Write the failing tests** in `menu.rs`:

```rust
#[test]
fn adding_and_wrapping_have_mac_keys() {
    let opt = Modifiers::META | Modifiers::ALT;
    for (item, code) in [
        (Item::Sphere, Code::KeyS), (Item::Cube, Code::KeyC), (Item::Plane, Code::KeyP),
        (Item::Cylinder, Code::KeyY), (Item::Cone, Code::KeyO), (Item::Light, Code::KeyL),
    ] {
        assert_eq!(key(Command::Add(item)), Some((opt, code)), "{item:?}");
    }
    assert_eq!(key(Command::Wrap(Wrap::Group)), Some((Modifiers::META, Code::KeyG)));
    assert_eq!(key(Command::Wrap(Wrap::Csg)), Some((opt, Code::KeyG)));
}

#[test]
fn no_two_commands_share_a_key_and_none_is_the_systems() {
    let keys: Vec<_> = ALL.iter().filter_map(|&c| key(c)).collect();
    for (i, k) in keys.iter().enumerate() {
        assert!(!keys[i + 1..].contains(k), "{k:?} twice");
    }
    let cmd = Modifiers::META;
    let opt = cmd | Modifiers::ALT;
    for taken in [(cmd, Code::KeyH), (cmd, Code::KeyM), (cmd, Code::KeyQ), (cmd, Code::KeyW),
                  (cmd, Code::Comma), (cmd, Code::Space), (opt, Code::Escape), (opt, Code::KeyD)] {
        assert!(!keys.contains(&taken), "{taken:?} is the system's");
    }
}
```

Update `labels_and_keys_are_the_menus` (it asserts `key(Add(Cone)) == None`) to the new key.

- [ ] **Step 2: Run them** — `cargo test --lib menu` → FAIL (keys are `None`).

- [ ] **Step 3: Implement** the keys in `key()`; in `help.rs`'s `chips` key-name table add `KeyC "C"`, `KeyG "G"`, `KeyP "P"`, `KeyY "Y"` (S, O, L, D exist — add any missing).

- [ ] **Step 4: Run** — `cargo test --lib` → all pass (`every_menu_key_has_a_name` included).

- [ ] **Step 5: Commit** — `git add src/menu.rs src/help.rs && git commit -m "ENHANCEMENT: Add items on ⌥⌘S C P Y O L, Group ⌘G, Make CSG ⌥⌘G (milestone 36)"`

### Task 2: `keys.rs` — what a key does on a shaded box

**Files:**
- Create: `rtc-edit/src/keys.rs`; Modify: `rtc-edit/src/lib.rs` (`pub mod keys;`)

**Interfaces:**
- Produces:

```rust
pub enum ShadedKey { Char(char), Backspace, Escape, Enter }
pub enum ShadedAction { EditWith(char), Empty, Reset, ToTree, Edit }
pub fn shaded_key(key: ShadedKey, red: bool) -> ShadedAction;
/// Whether a key press with these modifiers is typing (a character goes
/// into a box): none, or Shift only.
pub fn is_typing(shift: bool, command: bool, control: bool, alt: bool) -> bool;
```

(Arrows stay on `Message::Move` as now; they need no decision.) Derive `Debug, Clone, Copy, PartialEq, Eq`.

- [ ] **Step 1: Write the failing tests:**

```rust
#[test]
fn a_typed_character_edits_with_it() {
    assert_eq!(shaded_key(ShadedKey::Char('2'), false), ShadedAction::EditWith('2'));
    assert_eq!(shaded_key(ShadedKey::Char('-'), true), ShadedAction::EditWith('-'));
}
#[test]
fn backspace_empties() { assert_eq!(shaded_key(ShadedKey::Backspace, false), ShadedAction::Empty); }
#[test]
fn escape_on_a_red_box_resets_first() {
    assert_eq!(shaded_key(ShadedKey::Escape, true), ShadedAction::Reset);
    assert_eq!(shaded_key(ShadedKey::Escape, false), ShadedAction::ToTree);
}
#[test]
fn enter_edits() { assert_eq!(shaded_key(ShadedKey::Enter, false), ShadedAction::Edit); }
#[test]
fn typing_with_shift_still_types() {
    assert!(is_typing(false, false, false, false));
    assert!(is_typing(true, false, false, false));
    for (c, k, a) in [(true, false, false), (false, true, false), (false, false, true)] {
        assert!(!is_typing(false, c, k, a));
    }
}
```

- [ ] **Step 2: Run** — `cargo test --lib keys` → compile error (module missing).
- [ ] **Step 3: Implement** the two functions.
- [ ] **Step 4: Run** — `cargo test --lib keys` → 5 pass.
- [ ] **Step 5: Commit** — `git add src/keys.rs src/lib.rs && git commit -m "ENHANCEMENT: keys::shaded_key decides a shaded box's keys (milestone 36)"`

### Task 3: the editor uses the scheme; help, hint, README

**Files:**
- Modify: `rtc-edit/src/main.rs`, `rtc-edit/src/windows.rs` (drop `PLAIN_KEYS`), `rtc-edit/src/help.rs`, `rtc-edit/README.md`

**Interfaces:**
- Consumes: `keys::{ShadedKey, ShadedAction, shaded_key, is_typing}`; `edit::place` (milestone 35).
- Produces: `Message::Backspace`; `Editor::add_hint()` text `new shapes go …`.

- [ ] **Step 1: Write the failing help test** (replaces `every_letter_the_help_names_reaches_the_editor`, `the_tree_lists_the_wrap_keys`, `the_tree_lists_the_duplicate_keys`):

```rust
#[test]
fn the_editors_keys_have_no_plain_letters() {
    for section in sections() {
        for group in section.groups.iter().filter(|g| !["rtc-metal", "Mouse"].contains(&g.title)) {
            for entry in &group.entries {
                // A letter chip with a modifier chip before it is a Cmd key.
                for (i, chip) in entry.chips.iter().enumerate() {
                    if let Chip::Key(k) = chip
                        && k.len() == 1 && k.chars().all(|c| c.is_ascii_alphabetic())
                    {
                        assert!(i > 0 && matches!(entry.chips[i - 1], Chip::Modifier(_)),
                            "{k} in {} ({})", group.title, entry.text);
                    }
                }
            }
        }
    }
}
```

Run `cargo test --lib help` → FAIL on the Tree group's `a`/`h`.

- [ ] **Step 2: Rewrite the help groups.** Tree: `↑ ↓` select the previous or next row; `← →` fold or unfold; `Enter` shade the item's first box. Shaded box: arrows move the shading; `Enter` edit it, cursor at the end; `any key` (a `Word` chip) "type to replace the value and edit it"; `⌫` "empty it, if the box may be empty"; `Esc` "put the scene's value back on a red box; else back to the tree". Remove the "letters act only with no modifier held" line. Run `cargo test --lib help` → PASS.

- [ ] **Step 3: Rewire `main.rs`.**
  - `key_message`: `Named::Backspace` with `plain` → `Message::Backspace`; `Key::Character(c)` when `ignored` and `keys::is_typing(…)` → `Message::Key(first char)`; everything else (`OTHER`) goes. Remove `windows::PLAIN_KEYS`.
  - Remove `pending` and its handling in `handle` (and the `a`/`w` status hints), `letter()`, and the `h j k l` / `a d w y` arms of `key()`. `key(c)`: with a shaded box (`self.left`), `shaded_key(Char(c), red)` → `EditWith(c)`: `edit_as(field, c.to_string(), "change")` then `start_editing(field)`; with nothing shaded, nothing.
  - `Message::Backspace`: with a shaded box, the old `x` body as `fn empty_box(&mut self, field: Field)`.
  - `Message::Escape(false)` (nothing being edited): with a shaded red box → `reset(field)` and stay shaded; else `left = None` (as now).
  - `add_hint()` → `new shapes go into/after <label>` / `new shapes go at the end`; show it as a small `text` line under the tree, and wrap each `+` add button in `tooltip(button, add_hint, tooltip::Position::Bottom)`.
  - Run `cargo test && cargo clippy --all-targets -- -D warnings` → pass, no warnings.

- [ ] **Step 4: README.** Menu table: the new keys on Add, Group, Make CSG; the tree/box keys table to the new map (no letters); "Adding and deleting", "Duplicate", "Groups and CSG" to ⌥⌘/⌘G/⌥⌘G/⌘D/⌘⌫; the add hint under the tree; milestone 36 done.

- [ ] **Step 5: Commit** — `git add src/main.rs src/windows.rs src/help.rs README.md && git commit -m "ENHANCEMENT: no plain letter keys; typing, ⌫ and Esc act on a shaded box; the add hint sits under the tree (milestone 36)"`

- [ ] **Step 6: Install** — `cd .. && cargo xtask bundle --install` → installed. Hand the user the spec's five checks by eye.
