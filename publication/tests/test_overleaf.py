"""Edit-sheet cards, applied the way the sheet tells the author to, must give the draft."""

from __future__ import annotations

import re
import unittest

from publication import overleaf


def locate(text: str, fragment: str, start: int = 0) -> int:
    """Overleaf's default search: literal, case-insensitive."""
    index = text.lower().find(fragment.lower(), start)
    assert index >= 0, fragment
    return index


def apply(text: str, card: overleaf.Card) -> str:
    at = locate(text, card.find)
    if card.kind in ("inline", "line"):
        return text[:at] + card.paste + text[at + len(card.find):]
    if card.kind == "insert-after":
        at += len(card.find)
        return text[:at] + card.paste + text[at:]
    if card.kind == "insert-before":
        return text[:at] + card.paste + text[at:]
    # Block: the author selects from the start anchor to the end anchor; an anchor that
    # is not unique carries a note with the line to use instead.
    start = text.find(card.before)
    assert start >= 0 and text.count(card.before) == 1
    stop = start + len(card.before)
    assert card.before.startswith(card.find) and card.before.endswith(card.end)
    if not card.note:
        assert at == start and locate(text, card.end) + len(card.end) == stop
    return text[:start] + card.paste + text[stop:]


def apply_all(old: str, new: str) -> str:
    text = old
    for card in overleaf.make_cards("paper.tex", old, new):
        text = apply(text, card)
    return text


OLD = r"""\section*{Methods}

\paragraph{Data.} For the lineage tree, parseable versions were downloaded from WormWeb. The tree includes unique identifiers for each cell.

%\paragraph{Old.} A commented paragraph.
\begin{algorithm}
\State $x \gets 1$
\end{algorithm}

\paragraph{Null models.} To evaluate the likelihood that a random lineage would fall close to the front, we generated nulls.
\begin{algorithm}
\State $y \gets 2$
\end{algorithm}
"""


class CardsTest(unittest.TestCase):
    def test_one_word_change_is_a_small_unique_find(self):
        new = OLD.replace("parseable versions", "machine-readable versions")
        cards = overleaf.make_cards("paper.tex", OLD, new)
        self.assertEqual([c.kind for c in cards], ["inline"])
        self.assertLess(len(cards[0].find), 60)
        self.assertTrue(overleaf.unique(cards[0].find, OLD))
        self.assertEqual(apply_all(OLD, new), new)

    def test_text_appended_at_end_of_line(self):
        new = OLD.replace("we generated nulls.", "we generated nulls. Each null keeps the cells.")
        self.assertEqual(apply_all(OLD, new), new)

    def test_two_edits_in_one_paragraph(self):
        new = OLD.replace("parseable", "readable").replace("unique identifiers", "a unique identifier")
        self.assertEqual(apply_all(OLD, new), new)

    def test_edits_in_one_sentence_make_one_card(self):
        new = OLD.replace("parseable versions were downloaded from WormWeb",
                          "machine-readable versions were obtained from WormWeb")
        cards = overleaf.make_cards("paper.tex", OLD, new)
        self.assertEqual([c.kind for c in cards], ["inline"])
        self.assertEqual(apply_all(OLD, new), new)

    def test_inserted_paragraph(self):
        new = OLD.replace("\n\n%\\paragraph{Old.}", "\n\n\\paragraph{Cohort.} The cohort has 275 edges.\n\n%\\paragraph{Old.}")
        cards = overleaf.make_cards("paper.tex", OLD, new)
        self.assertTrue(all(c.kind.startswith("insert") for c in cards))
        self.assertEqual(apply_all(OLD, new), new)

    def test_paragraph_inserted_between_blank_lines(self):
        old = "A paragraph that stays as it is.\n\n\n% a comment line that also stays\n"
        new = "A paragraph that stays as it is.\n\nA new paragraph.\n\n\n% a comment line that also stays\n"
        cards = overleaf.make_cards("paper.tex", old, new)
        self.assertEqual([c.kind for c in cards], ["insert-after"])
        self.assertEqual(apply_all(old, new), new)

    def test_block_with_repeated_end_line_warns(self):
        start = OLD.index("%\\paragraph{Old.}")
        end = OLD.index("\\end{algorithm}") + len("\\end{algorithm}")
        new = OLD[:start] + "\\paragraph{Layers.} Each layer is reassigned.\nA second line." + OLD[end:]
        cards = overleaf.make_cards("paper.tex", OLD, new)
        self.assertEqual([c.kind for c in cards], ["block"])
        self.assertIn("End text occurs more than once", cards[0].note)
        self.assertEqual(apply_all(OLD, new), new)

    def test_rewritten_paragraph_is_one_line_card(self):
        new = OLD.replace("To evaluate the likelihood that a random lineage would fall close to the front, we generated nulls.",
                          "Cousin shuffles permute terminal cells among the parent slots of a shared ancestor.")
        cards = overleaf.make_cards("paper.tex", OLD, new)
        self.assertEqual([c.kind for c in cards], ["line"])
        self.assertEqual(apply_all(OLD, new), new)

    def test_rewritten_section_is_one_block(self):
        new = (OLD.split("\\paragraph{Data.}")[0]
               + "\\paragraph{Cohort.} A new first paragraph.\n\\[\nx = 1\n\\]\nIt continues.\n\n"
               + "\\paragraph{Costs.} A second paragraph.\n")
        cards = overleaf.make_cards("paper.tex", OLD, new)
        self.assertEqual([c.kind for c in cards], ["block"])
        self.assertEqual(apply_all(OLD, new), new)

    def test_small_edits_across_a_blank_line_stay_inline(self):
        new = OLD.replace("parseable", "readable").replace("%\\paragraph{Old.} A commented", "%\\paragraph{Old.} One commented")
        cards = overleaf.make_cards("paper.tex", OLD, new)
        self.assertEqual({c.kind for c in cards}, {"inline"})
        self.assertEqual(apply_all(OLD, new), new)

    def test_cards_run_bottom_to_top(self):
        new = OLD.replace("parseable", "readable").replace("we generated nulls", "we generated cousin shuffles")
        lines = [c.line for c in overleaf.make_cards("paper.tex", OLD, new)]
        self.assertEqual(lines, sorted(lines, reverse=True))
        self.assertEqual(apply_all(OLD, new), new)

    def test_state_of_a_card_in_a_later_snapshot(self):
        self.assertEqual(overleaf.card_state("old words", "new words", "x new words y"), "applied")
        self.assertEqual(overleaf.card_state("old words", "new words", "x old words y"), "open")
        self.assertEqual(overleaf.card_state("old words", "new words", "x other y"), "changed")
        self.assertEqual(overleaf.card_state("gone", "", "x y"), "applied")

    def test_sheet_page_escapes_tex(self):
        new = OLD.replace("parseable", r"\emph{parseable}")
        page = overleaf.render(overleaf.make_cards("paper.tex", OLD, new), {"snapshot": "0" * 40, "created": "now"})
        self.assertIn(r"\emph{parseable}", page)
        self.assertIsNone(re.search(r"<script>(?!\s*const KEY)", page))


if __name__ == "__main__":
    unittest.main()
