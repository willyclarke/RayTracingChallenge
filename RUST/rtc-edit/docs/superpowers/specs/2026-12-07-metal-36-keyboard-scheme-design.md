# Milestone 36: one keyboard scheme, the Mac way

Branch `metal/36-keyboard-scheme`, merged into develop with `--no-ff` when
done. After 35 (Duplicate), the user found the editor's keys confusing:
vim-like letters (`hjkl`, `i c x u`, `a`+letter, `d d`, `y y`, `w g/c`) grew
beside the Mac's Cmd keys, one command at a time, and they clash (`u` didn't
undo; `w` and `g` once never reached the editor).

## Goal

One scheme, designed as a whole: a Mac app first.

Success:
- Every command with a key is a menu item showing that key; a Mac user
  can guess the keys.
- The editor has no plain letter keys; plain typing only edits a box.
- No key means different things in different places without showing it.
- The help page and README show the new map, and a test keeps the help
  free of plain letter keys.

## Out of scope

- The viewer's keys (Space, `i`, `[`, `]`, ⌘1, ⌘2, ⌘H): another window and
  app; unchanged.
- Mouse use.
- `u` / Ctrl-R undo and redo (noted earlier as a candidate): superseded,
  ⌘Z / ⇧⌘Z are the keys.
- A key for "edit with the cursor at the start" (`i` today): a click does it.

## Decisions

- A Mac app first: menu commands on Cmd keys; the tree and boxes on
  arrows, Enter, Tab, Esc and ⌫; no plain letter keys.
- Adding keeps today's letters behind ⌥⌘ instead of `a`.
- Group is ⌘G (as in Keynote, Pages, Freeform); Make CSG is ⌥⌘G.
- Typing on a shaded box starts editing with that character replacing the
  text, as in a spreadsheet cell.

## The key map

Menu commands:

| Command | Key | Was |
|---|---|---|
| New, Open…, Save, Save As… | ⌘N, ⌘O, ⌘S, ⇧⌘S | same |
| Undo, Redo | ⌘Z, ⇧⌘Z | same |
| Delete | ⌘⌫ | also `d d` |
| Duplicate | ⌘D | also `y y` |
| Add Sphere, Cube, Plane, Cylinder, Cone, Light | ⌥⌘S, ⌥⌘C, ⌥⌘P, ⌥⌘Y, ⌥⌘O, ⌥⌘L | `a` + s c p y o l |
| Group | ⌘G | `w g` |
| Make CSG | ⌥⌘G | `w c` |
| Load Edits, Start Viewer, Keep | ⌘L, ⌘R, ⌘K | same |

The tree (no box shaded):
- ↑ ↓: previous or next row; ← →: fold or unfold; Enter: shade the first
  box. (`h j k l` go.)

A shaded box:
- Arrows: move the shading (`h j k l` go).
- Enter: edit, cursor at the end (`i` goes).
- A typed character: edit, the box's text replaced by it (`c` goes).
- ⌫: empty the box if it may be empty (`x` goes).
- Esc: on a red box, put the scene's value back and stay shaded (`u`
  goes); otherwise back to the tree.

While editing: Enter, Esc, Tab, ⇧Tab as now.

## Design

### `menu.rs`

`key()` gains the Add keys (`Modifiers::META | Modifiers::ALT` with
`Code::KeyS/C/P/Y/O/L`), Group (⌘, `Code::KeyG`) and Make CSG (⌥⌘G). The
help page's Menus section and its key-name table (S, C, P, Y, O, L, G, and
the ⌥ modifier chip) follow.

### `main.rs`

- Removed: `shortcut()`'s plain-letter path and `windows::PLAIN_KEYS`; the
  second-key waits (`pending` with `a`, `d`, `w`, `y`) and their status
  hints; `h j k l`; `i c x u` (`letter`).
- A pure `fn shaded_key(key: ShadedKey, red: bool, emptiable: bool) ->
  ShadedAction` decides a shaded box's keys: `Type(c)` → `EditWith(c)`;
  `Backspace` → `Empty` if emptiable, else `Nothing`; `Escape` → `Reset` if
  red, else `ToTree`; `Enter` → `Edit`; arrows → `Move`. It lives in the
  library (`windows.rs` or a new small module) so it is unit-tested; the
  glue in `main.rs` carries the actions out with the existing functions
  (`start_editing`, the `x` and `u` code paths, the tree move).
- Typing with nothing shaded does nothing.
- Milestone 35's add hint moves from the `a` status to a line under the
  tree, `new shapes go into group — pips` / `… after sphere` / `… at the
  end`, from `edit::place`, and the + buttons' tooltips.

### `help.rs`

The Tree and Shaded box sections show the new map. The test that checked
help letters against `PLAIN_KEYS` becomes: the editor's sections (all but
the viewer's) list no single plain letter key.

## Testing

- `menu.rs`: the new keys and their menus; every key unique across all
  commands; no key is one macOS keeps (⌘H, ⌘M, ⌘Q, ⌘W, ⌘,, ⌘Space,
  ⌥⌘Esc, ⌥⌘D for the Dock).
- `shaded_key`: one test per row of the shaded-box table.
- `help.rs`: no plain letters in the editor's sections; the existing
  every-menu-command and every-key-has-a-name tests.

Checked by eye:
1. Each ⌥⌘ add key adds its shape; the Scene menu shows the keys.
2. ⌘G and ⌥⌘G wrap the selection.
3. On a shaded number box: `2` replaces the value and edits; ⌫ empties an
   optional box; Esc on a red box restores the value.
4. `a d y w h j k l` in the tree do nothing.
5. The help window shows the new map; the line under the tree names where
   a new shape goes.

## Docs

rtc-edit's README: the key tables; "Adding and deleting", "Duplicate" and
"Groups and CSG" use the new keys; milestone 36 marked done.
