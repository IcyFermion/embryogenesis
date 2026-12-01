"""Exchange with the authors' Overleaf project, which runs in review mode.

The Overleaf project is the master copy of the manuscript text, captions included
(author, 2026-11-16). Text reaches it only through the Overleaf editor with Track
Changes on, so that every change shows as a suggestion; a file upload or a Git push
would overwrite it untracked. This module keeps a local mirror of the project and
turns local drafts into an edit sheet that is applied by hand.

``paper/`` (Git-ignored by this repository) is its own Git repository:

- branch ``overleaf``: one commit per downloaded snapshot (Menu > Download > Source);
- branch ``draft`` (checked out): local edits on top of the latest snapshot.

A snapshot shows every pending suggestion as accepted and holds no review comments.
Files that exist only locally (Figure 1's sources in ``paper/FIGS``) are never
tracked, so a sync never deletes them.

    python -m publication.overleaf sync [ZIP]    # commit a snapshot, rebase the draft, report
    python -m publication.overleaf sync --working-tree   # the download was copied over paper/
    python -m publication.overleaf sheet [--open]  # edit sheet: draft against the snapshot
    python -m publication.overleaf compile       # tectonic build of the draft into paper/build/
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import datetime as dt
import difflib
import html
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
MAIN = "paperv2.tex"
SNAPSHOT, DRAFT = "overleaf", "draft"
# Never part of a snapshot or the draft: the sheet and build folders, and Figure 1D's
# source, which the v2 build reads from paper/FIGS but Overleaf does not hold.
LOCAL_ONLY = ("edits/", "build/", "FIGS/FigX_distances_schematic.pdf")
ZIP_GLOB = "/mnt/c/Users/*/Downloads/embryogenesis_pareto*.zip"
TEXT_SUFFIXES = (".tex", ".bib")
MIN_FIND = 15                              # shortest Find string, in characters


# ----------------------------------------------------------------------------- git

def git(*args: str, env: dict | None = None, check: bool = True) -> str:
    result = subprocess.run(["git", "-C", str(PAPER), *args], text=True, capture_output=True,
                            env={**os.environ, **(env or {})})
    if check and result.returncode:
        raise SystemExit(f"git {' '.join(args)} failed:\n{result.stdout}{result.stderr}")
    return result.stdout.strip()


def ref(name: str) -> str | None:
    out = git("rev-parse", "--verify", "--quiet", f"refs/heads/{name}", check=False)
    return out or None


def show(rev: str, path: str) -> str:
    """File contents at a revision, byte for byte (``git`` strips its output)."""
    result = subprocess.run(["git", "-C", str(PAPER), "show", f"{rev}:{path}"], capture_output=True, check=True)
    return result.stdout.decode()


def in_rev(rev: str, path: str) -> bool:
    return subprocess.run(["git", "-C", str(PAPER), "cat-file", "-e", f"{rev}:{path}"],
                          capture_output=True).returncode == 0


def init_repo() -> None:
    PAPER.mkdir(exist_ok=True)
    git("init", "--quiet", "-b", SNAPSHOT)
    git("config", "user.name", "Overleaf mirror")
    git("config", "user.email", "overleaf-mirror@localhost")
    exclude = PAPER / ".git" / "info" / "exclude"
    exclude.parent.mkdir(parents=True, exist_ok=True)
    exclude.write_text("".join(f"/{p}\n" for p in LOCAL_ONLY))


# ------------------------------------------------------------------------- sync

def newest_zip() -> Path:
    import glob
    found = sorted((Path(p) for p in glob.glob(ZIP_GLOB)), key=lambda p: p.stat().st_mtime)
    if not found:
        raise SystemExit(f"No Overleaf download matches {ZIP_GLOB}; pass the zip path.")
    return found[-1]


def snapshot(source: Path | None) -> tuple[str | None, str]:
    """Commit an Overleaf download on ``overleaf`` without touching the working tree.

    ``source`` is the downloaded zip, or None for files already copied over paper/."""
    previous = ref(SNAPSHOT)
    with tempfile.TemporaryDirectory() as tmp:
        tree_dir = Path(tmp) / "tree"
        if source is None:
            names = git("ls-files", "-z", "--cached", "--others", "--exclude-standard").split("\0")
            for name in filter(None, names):
                if (PAPER / name).is_file():
                    (tree_dir / name).parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(PAPER / name, tree_dir / name)
            stamp, label = dt.datetime.now().isoformat(timespec="minutes"), "files copied into paper/"
        else:
            with zipfile.ZipFile(source) as archive:
                members = [m for m in archive.infolist()
                           if not m.is_dir() and not m.filename.startswith("__MACOSX/")]
                for member in members:
                    target = (tree_dir / member.filename).resolve()
                    if tree_dir.resolve() not in target.parents:
                        raise SystemExit(f"Unsafe path in zip: {member.filename}")
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(archive.read(member))
            stamp = dt.datetime.fromtimestamp(source.stat().st_mtime).isoformat(timespec="minutes")
            label = source.name
        env = {"GIT_INDEX_FILE": str(Path(tmp) / "index")}
        git("--work-tree", str(tree_dir), "add", "-A", "--force", ".", env=env)
        tree = git("write-tree", env=env)
    if previous and git("rev-parse", f"{previous}^{{tree}}") == tree:
        return previous, previous
    parents = ["-p", previous] if previous else []
    commit = git("commit-tree", tree, *parents, "-m", f"Overleaf snapshot {stamp} ({label})")
    git("update-ref", f"refs/heads/{SNAPSHOT}", commit)
    return previous, commit


def sync_working_tree() -> int:
    """For a download copied straight over paper/: the working tree becomes the snapshot.

    The draft's commits cannot be told apart from Overleaf text any more, so they are kept
    on a backup branch and the draft restarts from the snapshot; edits still missing from
    Overleaf are re-applied by hand (the backup's diff against the snapshot lists them)."""
    if git("rev-parse", "--abbrev-ref", "HEAD") != DRAFT:
        raise SystemExit(f"paper/ is not on branch {DRAFT}; finish the rebase first.")
    backup = f"draft-before-{dt.date.today().isoformat()}"
    git("branch", "--force", backup, DRAFT)
    previous, current = snapshot(None)
    print(f"Snapshot {current[:10]} from the files in paper/; the old draft is on branch {backup}.")
    if previous != current:
        print(git("diff", "--stat", previous, current))
    report_sheet_status(current)
    git("reset", "--quiet", "--mixed", SNAPSHOT)       # the working tree already holds the snapshot
    left = git("diff", "--stat", SNAPSHOT, backup)
    print(f"{backup} differs from the snapshot in:\n{left}" if left else f"{backup} equals the snapshot.")
    return 0


def sync(zip_path: Path) -> int:
    first = not (PAPER / ".git").exists()
    if first:
        init_repo()
    elif git("rev-parse", "--abbrev-ref", "HEAD") != DRAFT:
        raise SystemExit(f"paper/ is not on branch {DRAFT} (rebase in progress?); finish that first.")
    if not first and git("status", "--porcelain", "--untracked-files=no"):
        git("commit", "--quiet", "-am", "draft: work in progress")
    previous, current = snapshot(zip_path)
    print(f"Snapshot {current[:10]} from {zip_path}")
    if first:
        git("update-ref", f"refs/heads/{DRAFT}", current)
        git("symbolic-ref", "HEAD", f"refs/heads/{DRAFT}")
        git("reset", "--quiet")
        local = git("status", "--porcelain")
        print("Initialised paper/ as a Git repository (branches overleaf, draft).")
        if local:
            print("Files that differ from the snapshot or exist only locally:\n" + local)
        return 0
    if previous == current:
        print("No change since the previous snapshot.")
        report_sheet_status(current)
        return 0
    print(git("diff", "--stat", previous, current))
    # Once every card of the last sheet is in the snapshot, the draft commit the sheet was
    # made from is already in Overleaf: replay only the edits made after it. Replaying the
    # earlier commits would conflict with the pasted text.
    record, states = report_sheet_status(current)
    sheet_commit = (record or {}).get("draft_commit")
    landed = bool(states) and all(s == "applied" for s in states)
    if landed and sheet_commit and is_ancestor(sheet_commit, DRAFT):
        command = ["rebase", "--quiet", "--onto", SNAPSHOT, sheet_commit, DRAFT]
        print(f"Every card landed: replaying only the draft edits after {sheet_commit[:10]}.")
    else:
        command = ["rebase", "--quiet", SNAPSHOT]
    rebase = subprocess.run(["git", "-C", str(PAPER), *command], text=True, capture_output=True)
    if rebase.returncode:
        print("The draft conflicts with the new snapshot; resolve in paper/, then "
              "`git -C paper rebase --continue`.\n" + rebase.stdout + rebase.stderr)
        return 2
    left = git("diff", "--stat", SNAPSHOT, DRAFT)
    print("Draft edits not yet in Overleaf:\n" + left if left else "The draft equals the snapshot.")
    return 0


def is_ancestor(commit: str, branch: str) -> bool:
    return subprocess.run(["git", "-C", str(PAPER), "merge-base", "--is-ancestor", commit, branch],
                          capture_output=True).returncode == 0


def report_sheet_status(rev: str) -> tuple[dict | None, list[str]]:
    """Print which cards of the last edit sheet are in snapshot ``rev``; return the record and states."""
    record = PAPER / "edits" / "edits.json"
    if not record.exists():
        return None, []
    data = json.loads(record.read_text())
    texts: dict[str, str] = {}
    states = []
    for card in data["cards"]:
        if card["file"] not in texts:
            texts[card["file"]] = show(rev, card["file"]) if in_rev(rev, card["file"]) else ""
        state = card_state(card["before"], card["after"], texts[card["file"]])
        states.append(state)
        if state != "applied":
            print(f"  card {card['id']:>2} ({card['where']}): {state}")
    counts = {k: states.count(k) for k in ("applied", "open", "changed")}
    print(f"Edit sheet of {data['created']}: " + ", ".join(f"{v} {k}" for k, v in counts.items()))
    return data, states


def card_state(before: str, after: str, text: str) -> str:
    if after and after in text:
        return "applied"
    if not after and before and before not in text:
        return "applied"
    return "open" if before and before in text else "changed"


# ------------------------------------------------------------------------ cards

@dataclass
class Card:
    id: int
    file: str
    kind: str          # inline | line | block | insert-after | insert-before
    where: str         # heading and snapshot line numbers
    line: int          # first snapshot line (1-based), for ordering
    find: str          # text to locate (Ctrl+F); for block cards, the start anchor
    end: str           # block cards: end anchor
    before: str        # snapshot text the card replaces ("" for inserts)
    after: str         # text after the card is applied
    paste: str         # what to paste over the selection or at the cursor
    note: str = ""     # warning shown on the card (an anchor that is not unique)


TOKEN = re.compile(r"\s+|[^\s]+")
HEADING = re.compile(r"\\(section|subsection|subsubsection|paragraph)\*?\{([^}]*)\}")


def unique(fragment: str, text: str) -> bool:
    """Overleaf's search is literal and case-insensitive by default."""
    return bool(fragment.strip()) and text.lower().count(fragment.lower()) == 1


def heading_index(lines: list[str]) -> list[str]:
    current, out = "start", []
    for line in lines:
        if not line.lstrip().startswith("%"):
            match = HEADING.search(line)
            if match:
                current = re.sub(r"\\[a-zA-Z@]+\s*|[{}$]", "", match.group(2)).strip() or current
        out.append(current)
    return out


SENTENCE_END = re.compile(r"[.?!][)}\]]*$")


def line_hunks(a: list[str], b: list[str]) -> list[list[int]]:
    """Word-level hunks [i1, i2, j1, j2] between two token lists.

    Hunks in the same sentence are merged, so one card carries a sentence's edits."""
    hunks: list[list[int]] = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if tag == "equal":
            continue
        gap = a[hunks[-1][1]:i1] if hunks else []
        if hunks and (sum(not t.isspace() for t in gap) < 3
                      or not any(SENTENCE_END.search(t) for t in gap if not t.isspace())):
            hunks[-1][1], hunks[-1][3] = i2, j2
        else:
            hunks.append([i1, i2, j1, j2])
    return hunks


def expand(h: list[int], a: list[str], low: int, high: int, text: str) -> bool:
    """Widen hunk h over equal context in [low, high) until its Find string is unique."""
    i1, i2, j1, j2 = h
    left = True
    while True:
        fragment = "".join(a[i1:i2])
        # An empty fragment (a pure insertion, possibly at the end of the line) has no edges to check.
        edges_ok = i1 >= i2 or ((i1 == low or not a[i1].isspace()) and (i2 == high or not a[i2 - 1].isspace()))
        if len(fragment.strip()) >= MIN_FIND and unique(fragment, text) and edges_ok:
            h[:] = [i1, i2, j1, j2]
            return True
        can_left, can_right = i1 > low, i2 < high
        if not (can_left or can_right):
            h[:] = [i1, i2, j1, j2]
            return False
        if (left and can_left) or not can_right:
            i1, j1 = i1 - 1, j1 - 1
        else:
            i2, j2 = i2 + 1, j2 + 1
        left = not left


def inline_cards(old_line: str, new_line: str, text: str) -> list[tuple[str, str]] | None:
    """(find, replacement) pairs for one changed line, or None to replace the whole line."""
    a, b = TOKEN.findall(old_line), TOKEN.findall(new_line)
    hunks = line_hunks(a, b)
    if not hunks:
        return []
    changed = sum(len("".join(a[h[0]:h[1]])) for h in hunks)
    if changed > 0.6 * max(len(old_line), 1):
        return None
    k = 0
    while k < len(hunks):
        low = hunks[k - 1][1] if k else 0
        high = hunks[k + 1][0] if k + 1 < len(hunks) else len(a)
        if expand(hunks[k], a, low, high, text):
            k += 1
        elif k + 1 < len(hunks):                     # merge with the next hunk and retry
            hunks[k][1], hunks[k][3] = hunks[k + 1][1], hunks[k + 1][3]
            del hunks[k + 1]
        else:
            return None
    pairs = [("".join(a[i1:i2]), "".join(b[j1:j2])) for i1, i2, j1, j2 in hunks]
    for left, right in zip(hunks, hunks[1:]):         # widened hunks must not overlap
        if left[1] > right[0]:
            return None
    return pairs


def anchor(line: str, text: str, tail: bool) -> str:
    """Shortest end (tail) or start of a line that is unique in the document."""
    tokens = TOKEN.findall(line)
    for n in range(1, len(tokens) + 1):
        piece = "".join(tokens[-n:] if tail else tokens[:n])
        if len(piece.strip()) >= MIN_FIND and unique(piece, text) and not piece[0 if tail else -1].isspace():
            return piece
    return line


WEAK_LINE = 12      # lines shorter than this (blank lines, "\[", "}") do not split a change


def merged_opcodes(old_lines: list[str], new_lines: list[str]) -> list[tuple[str, int, int, int, int]]:
    """Line opcodes with changes joined across runs of short lines.

    A rewrite shares blank lines and display-math brackets with the text it replaces;
    without this, one rewritten section turns into many small cards."""
    out: list[list] = []
    for op in difflib.SequenceMatcher(None, old_lines, new_lines, autojunk=False).get_opcodes():
        tag, i1, i2, j1, j2 = op
        if (tag != "equal" and len(out) >= 2 and out[-1][0] == "equal" and out[-2][0] != "equal"
                and all(len(line.strip()) < WEAK_LINE for line in old_lines[out[-1][1]:out[-1][2]])):
            out.pop()
            out[-1] = ["replace", out[-1][1], i2, out[-1][3], j2]
        elif tag != "equal" and out and out[-1][0] != "equal":
            out[-1] = ["replace", out[-1][1], i2, out[-1][3], j2]
        else:
            out.append(list(op))
    return [tuple(op) for op in out]


def make_cards(path: str, old: str, new: str, start_id: int = 1) -> list[Card]:
    old_lines, new_lines = old.split("\n"), new.split("\n")
    where_at = heading_index(old_lines)
    cards: list[Card] = []

    def add(kind, i1, i2, find, end, before, after, paste, lines=None):
        span = f"line {i1 + 1}" if i2 - i1 <= 1 else f"lines {i1 + 1}-{i2}"
        where = f"{where_at[min(i1, len(where_at) - 1)]}, {span}"
        first, last = lines or (i1 + 1, i2)
        notes = [f"{label} text occurs more than once: use snapshot line {n}."
                 for label, text_, n in (("Find" if kind != "block" else "Start", find, first), ("End", end, last))
                 if text_ and not unique(text_, old)]
        cards.append(Card(0, path, kind, where, i1 + 1, find, end, before, after, paste, " ".join(notes)))

    for tag, i1, i2, j1, j2 in merged_opcodes(old_lines, new_lines):
        if tag == "equal":
            continue
        if tag == "insert":                           # slide up over blank lines to sit after text
            while i1 > 0 and not old_lines[i1 - 1].strip() and old_lines[i1 - 1] == new_lines[j2 - 1]:
                i1, i2, j1, j2 = i1 - 1, i2 - 1, j1 - 1, j2 - 1
        olds, news = old_lines[i1:i2], new_lines[j1:j2]
        before, after = "\n".join(olds), "\n".join(news)
        if tag == "replace" and len(olds) == len(news):
            pairs = [inline_cards(o, n, old) for o, n in zip(olds, news)]
            if all(p is not None for p in pairs):
                for offset, line_pairs in enumerate(pairs):
                    for find, repl in line_pairs:
                        add("inline", i1 + offset, i1 + offset + 1, find, "", find, repl, repl)
                continue
        if tag == "insert" or not before.strip():     # only blank lines go: insert the new ones
            above = next((k for k in range(i1 - 1, -1, -1) if old_lines[k].strip()), None)
            below = next((k for k in range(i2, len(old_lines)) if old_lines[k].strip()), None)
            if above is not None and (above == i1 - 1 or below is None):
                hook = anchor(old_lines[above], old, tail=True)
                add("insert-after", above, above + 1, hook, "", "", after, "\n" + after)
            elif below is not None:
                hook = anchor(old_lines[below], old, tail=False)
                add("insert-before", below, below + 1, hook, "", "", after, after + "\n")
            continue
        if len(olds) == 1 and unique(olds[0], old):
            add("line", i1, i2, olds[0], "", before, after, after)
        else:
            # The selection runs from the first to the last non-blank old line; blank lines
            # around it stay, so the same number are trimmed from the pasted text.
            first = next(k for k in range(i1, i2) if old_lines[k].strip())
            last = next(k for k in range(i2 - 1, i1 - 1, -1) if old_lines[k].strip())
            lead, trail = first - i1, i2 - 1 - last
            blank = [not line.strip() for line in news]
            lead_new = next((k for k, b in enumerate(blank) if not b), len(news))
            trail_new = next((k for k, b in enumerate(reversed(blank)) if not b), len(news))
            core = news[min(lead, lead_new):len(news) - min(trail, trail_new)]
            paste = "\n".join(core)
            add("block", i1, i2, anchor(old_lines[first], old, tail=False),
                anchor(old_lines[last], old, tail=True), "\n".join(old_lines[first:last + 1]), paste, paste,
                lines=(first + 1, last + 1))
    cards.sort(key=lambda c: -c.line)                 # bottom to top keeps line numbers valid
    for n, card in enumerate(cards, start_id):
        card.id = n
    return cards


# ------------------------------------------------------------------------ sheet

INSTRUCTIONS = {
    "inline": "Ctrl+F, paste <b>Find</b>, Enter, Esc; then paste <b>New</b> over the selection.",
    "line": "Ctrl+F, paste <b>Find</b> (the whole line), Enter, Esc; then paste <b>New</b> over the selection.",
    "block": "Select from the start of <b>Start</b> to the end of <b>End</b> (click, then Shift+click), "
             "then paste <b>New</b> over the selection.",
    "insert-after": "Ctrl+F, paste <b>Find</b> (it ends its line), Enter, Esc, press &rarr;; then paste <b>New</b>.",
    "insert-before": "Ctrl+F, paste <b>Find</b> (it starts its line), Enter, Esc, press &larr;; then paste <b>New</b>.",
}


def word_diff(before: str, after: str) -> str:
    a, b = TOKEN.findall(before), TOKEN.findall(after)
    out = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if tag in ("equal",):
            out.append(html.escape("".join(a[i1:i2])))
            continue
        if i2 > i1:
            out.append(f"<del>{html.escape(''.join(a[i1:i2]))}</del>")
        if j2 > j1:
            out.append(f"<ins>{html.escape(''.join(b[j1:j2]))}</ins>")
    return "".join(out)


def render(cards: list[Card], meta: dict) -> str:
    blocks = []
    for c in cards:
        payload = {"find": c.find, "end": c.end, "paste": c.paste}
        buttons = [f'<button data-copy="find">Copy {"Start" if c.kind == "block" else "Find"}</button>']
        if c.kind == "block":
            buttons.append('<button data-copy="end">Copy End</button>')
        buttons.append(f'<button data-copy="paste">Copy New{" (empty: delete)" if not c.paste.strip() else ""}</button>')
        if c.kind in ("inline", "line"):
            body = f'<div class="diff">{word_diff(c.before, c.after)}</div>'
        else:
            old_part = (f'<details><summary>Old text ({c.before.count(chr(10)) + 1} lines)</summary>'
                        f'<pre class="old">{html.escape(c.before)}</pre></details>') if c.before else ""
            anchors = f'<p class="anchor">Start: <code>{html.escape(c.find)}</code></p>'
            if c.kind == "block":
                anchors += f'<p class="anchor">End: <code>{html.escape(c.end)}</code></p>'
            else:
                anchors = f'<p class="anchor">Find: <code>{html.escape(c.find)}</code></p>'
            body = f'{anchors}{old_part}<pre class="new">{html.escape(c.after)}</pre>'
        blocks.append(
            f'<section class="card" id="c{c.id}" data-payload="{html.escape(json.dumps(payload))}">'
            f'<header><label><input type="checkbox" class="done"> <b>{c.id}</b></label>'
            f'<span class="kind">{c.kind}</span><span class="where">{html.escape(c.file)}: '
            f'{html.escape(c.where)}</span></header>'
            f'<p class="how">{INSTRUCTIONS[c.kind]}</p>'
            f'{f"<p class=note>{html.escape(c.note)}</p>" if c.note else ""}<div class="buttons">{"".join(buttons)}</div>{body}</section>')
    return PAGE.format(created=meta["created"], snapshot=meta["snapshot"][:10], count=len(cards),
                       sheet=meta["snapshot"][:10] + meta["created"], cards="\n".join(blocks))


PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Overleaf edit sheet</title>
<style>
:root {{ --bg:#fbfaf7; --fg:#1d1d1b; --muted:#6b6a65; --card:#ffffff; --line:#e3e1da;
        --ins:#d7f0dc; --del:#f7d9d6; --accent:#2f5d8a; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#1b1b1a; --fg:#ecebe6; --muted:#a3a29c; --card:#242423;
        --line:#3a3936; --ins:#1f4a2b; --del:#5a2723; --accent:#8db6e0; }} }}
body {{ background:var(--bg); color:var(--fg); font:15px/1.5 system-ui, sans-serif; margin:0; padding:16px; }}
main {{ max-width:980px; margin:0 auto; }}
h1 {{ font-size:20px; margin:0 0 4px; }} .meta {{ color:var(--muted); margin:0 0 16px; }}
.card {{ background:var(--card); border:1px solid var(--line); border-radius:8px; padding:12px 14px; margin:0 0 12px; }}
.card.is-done {{ opacity:.45; }}
header {{ display:flex; gap:10px; align-items:baseline; flex-wrap:wrap; }}
.kind {{ font-size:12px; padding:1px 6px; border-radius:4px; border:1px solid var(--line); color:var(--muted); }}
.where {{ color:var(--muted); font-size:13px; }}
.how {{ margin:6px 0; font-size:13px; color:var(--muted); }}
.buttons {{ display:flex; gap:8px; flex-wrap:wrap; margin:6px 0 8px; }}
button {{ font:inherit; font-size:13px; padding:4px 10px; border-radius:6px; border:1px solid var(--accent);
          background:transparent; color:var(--accent); cursor:pointer; }}
button.copied {{ background:var(--accent); color:var(--card); }}
.diff, pre {{ font:13px/1.45 ui-monospace, Menlo, Consolas, monospace; white-space:pre-wrap; word-break:break-word;
          margin:0; }}
pre {{ padding:8px; border-radius:6px; background:var(--bg); border:1px solid var(--line); max-height:28em; overflow:auto; }}
pre.new {{ border-left:3px solid #3c8c55; }} pre.old {{ border-left:3px solid #b5524a; }}
ins {{ background:var(--ins); text-decoration:none; }} del {{ background:var(--del); }}
code {{ font:12.5px ui-monospace, Menlo, Consolas, monospace; background:var(--bg); padding:1px 4px; border-radius:4px;
        word-break:break-word; }}
.anchor {{ margin:4px 0; font-size:13px; }}
.note {{ margin:4px 0; font-size:13px; color:#b5524a; }}
</style></head><body><main>
<h1>Overleaf edit sheet</h1>
<p class="meta">{count} cards against snapshot {snapshot}, made {created}. Turn on Track Changes first. Cards run from
the end of the document to the start, so the line numbers of the cards still to do stay valid.</p>
{cards}
</main>
<script>
const KEY = "overleaf-sheet-{sheet}";
let done = {{}};
try {{ done = JSON.parse(localStorage.getItem(KEY) || "{{}}"); }} catch (e) {{}}
function save() {{ try {{ localStorage.setItem(KEY, JSON.stringify(done)); }} catch (e) {{}} }}
async function copy(text) {{
  try {{ await navigator.clipboard.writeText(text); return; }} catch (e) {{}}
  const area = document.createElement("textarea"); area.value = text; document.body.appendChild(area);
  area.select(); document.execCommand("copy"); area.remove();
}}
document.querySelectorAll(".card").forEach(card => {{
  const payload = JSON.parse(card.dataset.payload);
  const box = card.querySelector(".done");
  box.checked = !!done[card.id]; card.classList.toggle("is-done", box.checked);
  box.addEventListener("change", () => {{ done[card.id] = box.checked; card.classList.toggle("is-done", box.checked); save(); }});
  card.querySelectorAll("button[data-copy]").forEach(button => button.addEventListener("click", async () => {{
    await copy(payload[button.dataset.copy]);
    document.querySelectorAll("button.copied").forEach(b => b.classList.remove("copied"));
    button.classList.add("copied");
  }}));
}});
</script></body></html>
"""


def changed_files() -> list[str]:
    names = git("diff", "--name-only", SNAPSHOT, "--").splitlines()
    return [n for n in names if n.endswith(TEXT_SUFFIXES) and (PAPER / n).exists()]


def sheet(open_page: bool) -> int:
    if not ref(SNAPSHOT):
        raise SystemExit("No snapshot yet: run `python -m publication.overleaf sync` first.")
    snapshot_rev = ref(SNAPSHOT)
    created = dt.datetime.now().isoformat(timespec="minutes")
    if git("status", "--porcelain", "--untracked-files=no"):   # a sheet always matches a commit
        git("commit", "--quiet", "-am", f"draft: edit sheet {created}")
    cards: list[Card] = []
    for name in changed_files():
        old = show(SNAPSHOT, name) if in_rev(SNAPSHOT, name) else ""
        cards += make_cards(name, old, (PAPER / name).read_text(), start_id=len(cards) + 1)
    meta = {"snapshot": snapshot_rev, "draft_commit": git("rev-parse", "HEAD"), "created": created}
    out = PAPER / "edits"
    out.mkdir(exist_ok=True)
    (out / "sheet.html").write_text(render(cards, meta))
    (out / "edits.json").write_text(json.dumps({**meta, "cards": [asdict(c) for c in cards]}, indent=1))
    print(f"{len(cards)} cards -> {out / 'sheet.html'}")
    for c in cards:
        print(f"  {c.id:>2} {c.kind:<13} {c.file}: {c.where}")
    if open_page:
        windows = subprocess.run(["wslpath", "-w", str(out / "sheet.html")], text=True,
                                 capture_output=True).stdout.strip()
        subprocess.run(["explorer.exe", windows], check=False)
    return 0


# ---------------------------------------------------------------------- compile

def compile_draft() -> int:
    tectonic = shutil.which("tectonic")
    if not tectonic:
        raise SystemExit("tectonic not found: activate the dev environment.")
    build = PAPER / "build"
    build.mkdir(exist_ok=True)
    result = subprocess.run([tectonic, "--keep-logs", "--outdir", str(build), MAIN], cwd=PAPER,
                            text=True, capture_output=True)
    log = (build / MAIN).with_suffix(".log")
    text = log.read_text(errors="replace") if log.exists() else ""
    undefined = sorted(set(re.findall(r"(Reference|Citation) [`']([^']+)' on page \d+ undefined", text)))
    pdf = build / MAIN.replace(".tex", ".pdf")
    errors = [l for l in (result.stdout + result.stderr).splitlines() if l.startswith("error")]
    overfull = len(re.findall(r"^Overfull \\hbox", text, re.M))
    print(f"{'FAILED' if result.returncode else 'Built'} {pdf}; overfull boxes: {overfull}")
    for kind, key in undefined:
        print(f"  undefined {kind.lower()}: {key}")
    for line in errors:
        print("  " + line)
    return 1 if result.returncode else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m publication.overleaf", description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p_sync = sub.add_parser("sync", help="commit a downloaded snapshot and rebase the draft onto it")
    p_sync.add_argument("zip", nargs="?", type=Path, help=f"default: newest {ZIP_GLOB}")
    p_sync.add_argument("--working-tree", action="store_true",
                        help="the download was copied over paper/: snapshot those files and restart the draft")
    p_sheet = sub.add_parser("sheet", help="write paper/edits/sheet.html for the draft's changes")
    p_sheet.add_argument("--open", action="store_true", help="open the sheet in the Windows browser")
    sub.add_parser("compile", help="build the draft with tectonic into paper/build/")
    args = parser.parse_args(argv)
    if args.command == "sync":
        if args.working_tree:
            return sync_working_tree()
        return sync(args.zip or newest_zip())
    if args.command == "sheet":
        return sheet(args.open)
    return compile_draft()


if __name__ == "__main__":
    sys.exit(main())
