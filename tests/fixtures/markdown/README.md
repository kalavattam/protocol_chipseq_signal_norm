
# Markdown policy test fixtures
These fixtures are synthetic micro-fixtures for fast, deterministic tests of the Markdown rules owned by [`markdown.md`](../../../docs/standards/markdown.md) and of the formatter in `dev/tools/markdown_format.py`.

They are intentionally small and hand-checkable. Running `make.sh` regenerates the fixture set deterministically.

Regenerate fixtures from the repository root with:
```bash
bash tests/fixtures/markdown/make.sh
```

Generated fixture outputs are ignored by Git. `tests/run_tests.sh` regenerates this fixture set automatically when required inputs are missing.

Each directory names the verdict the checker must return for the documents inside it, so a verdict with no fixture is visible as an absent directory rather than as a filename nobody happened to write. `format/` is the one directory that does not name a verdict, because its pairs claim a rewrite rather than a reading.

Because the outputs are ignored, they are also invisible to the Markdown checker itself, whose discovery lists tracked and non-ignored files. A document under `rejected/` therefore cannot be mistaken for maintained documentation violating the rule it exists to exercise, and the formatter needs no exclusion list of its own.

<br />

## Files
Readable provenance:
- `make.sh`

Generated documents the checker must accept:
- `accepted/anchors.md`: canonical anchor placement and casing
- `accepted/basic.md`: the ordinary document skeleton
- `accepted/blockquotes.md`: blockquote spacing and nesting
- `accepted/nested_fences.md`: a fenced block containing fences
- `accepted/section_boundaries.md`: canonical section breaks
- `accepted/standard_section.md`: the standard-document section form
- `accepted/list_markers.md`: unordered markers alternating `-` and `+` by depth, through an ordered level, with a fenced `*` list, a `+` child after a fence inside its item, and a `+` child after a lazy continuation line
- `accepted/fence_style.md`: backtick fences with info strings, and unlabeled and tilde fence lines that are literal content of a longer outer fence
- `accepted/list_indent.md`: nested items at their parent’s content column, three spaces in under `1.`, four under `10.`, and two-space levels under unordered markers
- `accepted/table_emoji.md`: a check mark, a copyright sign, and a wide character in table cells, an emoji in prose, and an emoji in a fenced table
- `accepted/list_kinds.md`: a blank line between a bulleted and a numbered list, in both orders and after a nested list
- `accepted/quotes.md`: curly quotes in prose, and straight quotes in a code span, a fence, a fence inside a blockquote, an HTML tag, link and image titles, a reference definition, an autolink, an escaped quote, and a table with a `Canonical description` column
- `accepted/heading_stops.md`: headings ending in a question mark, an ellipsis, and an ATX closing sequence, and a fenced heading with a full stop

Generated documents the checker must reject:
- `rejected/anchors.md`: a noncanonical anchor
- `rejected/blockquotes.md`: blockquote spacing faults
- `rejected/nested_fences.md`: a mishandled inner fence
- `rejected/section_boundaries.md`: six missing section breaks
- `rejected/spacing.md`: file-boundary, heading, colon, and list spacing faults
- `rejected/standard_section.md`: a malformed standard section
- `rejected/unclosed_fence.md`: a fence that never closes
- `rejected/list_markers.md`: seven `MD.LIST.MARKER` faults: a `*`, a child and a grandchild that break the alternation, a top-level `+`, an unordered child of an ordered item marked `-`, a `+` left of an ordered item’s content column, which starts a new top-level list, and a `+` indented under a `- - -` thematic break, which is no item
- `rejected/fence_style.md`: two advisory `MD.FENCE.STYLE` candidates: a tilde fence on line 4 and a backtick fence without an info string on line 9
- `rejected/list_indent.md`: six `MD.LIST.INDENT` faults, items off their parent’s content column: three and four spaces under `-`, five under `1.`, five under `10.`, and a `+` one or two spaces in after an ordered item, which starts a top-level list off column zero
- `rejected/table_emoji.md`: four `MD.TABLE.CANONICAL` emoji faults, one per table row: a face, a check mark with the emoji presentation selector, a flag, and a keycap
- `rejected/list_kinds.md`: two `MD.LIST.SPACING` faults, a blank line before a nested list and one between numbered peers, beside an allowed blank line between a bulleted and a numbered list
- `rejected/quotes.md`: five `MD.PROSE.QUOTES` faults, a straight quote in a heading, a paragraph, a list item, a table cell, and a blockquote
- `rejected/heading_stops.md`: three `MD.HEADING.CASE` faults: a formal heading, a heading with an ATX closing sequence, and an informal H7 heading, each ending in a full stop

Generated documents on a decision edge, which must still pass:
- `boundary/blockquotes.md`
- `boundary/nested_fences.md`

Generated documents the rule does not reach:
- `nonapplicable/blockquotes.md`
- `nonapplicable/nested_fences.md`
- `nonapplicable/list_markers.md`: `* * *` and `- - -` thematic breaks, which are not list items

Generated formatter pairs:
- `format/input.md` and `format/expected.md`
- `format/blockquotes_input.md` and `format/blockquotes_expected.md`
- `format/nested_fences_input.md` and `format/nested_fences_expected.md`

<br />

## Expected Markdown behavior
Every document under `accepted/`, `boundary/`, and `nonapplicable/` reports no deterministic finding. Each document under `rejected/` reports the rules named for it in the unit test and no others, so a regression that broadens one rule is separable from a regression that narrows another.

Each `format/` pair pins one rewrite and its fixpoint: formatting the input yields the expected document, and formatting the expected document yields itself.

<br />

## Current and deferred test coverage
Current coverage in `tests/unit/dev_audit/test_markdown_policy.py`:
- accepted documents report no deterministic finding;
- rejected documents report their own owned rules;
- boundary documents pass and survive formatting unchanged; and
- each formatter pair matches its expected output and is idempotent.

Deferred:
- table and link rendering, which the maintained corpus exercises directly and which no fixture would exercise more sharply; and
- multi-file discovery behavior, which belongs to the repository gate rather than to a unit fixture.
