//! What a key does in the editor's tree and boxes, apart from the menus'
//! Cmd keys: plain keys act only on a shaded box.

/// A plain key pressed while a box is shaded (arrows move the shading and
/// need no decision).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShadedKey {
    /// A typed character.
    Char(char),
    Backspace,
    Escape,
    Enter,
}

/// What the shaded box does with a key.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShadedAction {
    /// Edit it, its text replaced by this character.
    EditWith(char),
    /// Empty it, if the box may be empty.
    Empty,
    /// Put the scene's value back in a red box; it stays shaded.
    Reset,
    /// Leave the box for the tree.
    ToTree,
    /// Edit it, the cursor at the end.
    Edit,
}

/// What `key` does on a shaded box; `red` when the box holds text the scene
/// refused.
pub fn shaded_key(key: ShadedKey, red: bool) -> ShadedAction {
    match key {
        ShadedKey::Char(c) => ShadedAction::EditWith(c),
        ShadedKey::Backspace => ShadedAction::Empty,
        ShadedKey::Escape if red => ShadedAction::Reset,
        ShadedKey::Escape => ShadedAction::ToTree,
        ShadedKey::Enter => ShadedAction::Edit,
    }
}

/// Whether a key press with these modifiers is typing, a character for a
/// box: none held, or Shift only. ⌘, ⌃ and ⌥ make it a command.
pub fn is_typing(shift: bool, command: bool, control: bool, alt: bool) -> bool {
    let _ = shift;
    !command && !control && !alt
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_typed_character_edits_with_it() {
        assert_eq!(
            shaded_key(ShadedKey::Char('2'), false),
            ShadedAction::EditWith('2')
        );
        assert_eq!(
            shaded_key(ShadedKey::Char('-'), true),
            ShadedAction::EditWith('-')
        );
    }

    #[test]
    fn backspace_empties() {
        assert_eq!(shaded_key(ShadedKey::Backspace, false), ShadedAction::Empty);
    }

    #[test]
    fn escape_on_a_red_box_resets_first() {
        assert_eq!(shaded_key(ShadedKey::Escape, true), ShadedAction::Reset);
        assert_eq!(shaded_key(ShadedKey::Escape, false), ShadedAction::ToTree);
    }

    #[test]
    fn enter_edits() {
        assert_eq!(shaded_key(ShadedKey::Enter, false), ShadedAction::Edit);
    }

    #[test]
    fn typing_with_shift_still_types() {
        assert!(is_typing(false, false, false, false));
        assert!(is_typing(true, false, false, false));
        for (cmd, ctrl, alt) in [
            (true, false, false),
            (false, true, false),
            (false, false, true),
        ] {
            assert!(!is_typing(false, cmd, ctrl, alt));
        }
    }
}
