#!/usr/bin/env bash
# -*- coding: utf-8 -*-
#
# Script: make.sh
#
# Copyright 2026 by Kris Alavattam
# Email: kalavattam@gmail.com
#
# Anthropic Claude Code (Opus 5, Opus 5.5) was used in design, development, and
# documentation, with all output reviewed, edited, and approved by the author.
#
# Distributed under the MIT license.


# Require Bash >= 4.4 before doing any work.
if [[ -z "${BASH_VERSION:-}" ]]; then
    echo "error(make.sh):" \
        "this script must be run under Bash >= 4.4." >&2
    exit 1
elif ((
    BASH_VERSINFO[0] < 4
        || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 4 )
)); then
    echo "error($(basename "${BASH_SOURCE[0]}")):" \
        "this script requires Bash >= 4.4; current version is" \
        "'${BASH_VERSION}'." >&2
    exit 1
fi

# Run in safe mode, exiting on errors, unset variables, and pipe failures.
set -euo pipefail


# Resolve paths relative to 'tests/fixtures'.
dir_scr="$(cd "$(dirname "${BASH_SOURCE[0]}")" > /dev/null 2>&1 && pwd)"
dir_fix="${dir_scr}"

# Source shared fixture-generation helpers.
# shellcheck source=tests/support/fixture_helpers.sh
source "${dir_scr}/../../support/fixture_helpers.sh"

# Declare every generated path up front. The directory names the verdict the
# checker must return for the documents inside it, so a verdict with no fixture
# is visible as an absent directory rather than as a filename nobody wrote.
# 'format/' holds input and expected pairs for the formatter, which makes a
# claim about a rewrite rather than about a verdict.
dir_acc="${dir_fix}/accepted"
dir_bnd="${dir_fix}/boundary"
dir_nap="${dir_fix}/nonapplicable"
dir_rej="${dir_fix}/rejected"
dir_fmt="${dir_fix}/format"

fil_acc_anchors="${dir_acc}/anchors.md"
fil_acc_basic="${dir_acc}/basic.md"
fil_acc_quotes="${dir_acc}/blockquotes.md"
fil_acc_fences="${dir_acc}/nested_fences.md"
fil_acc_sections="${dir_acc}/section_boundaries.md"
fil_acc_standard="${dir_acc}/standard_section.md"
fil_acc_markers="${dir_acc}/list_markers.md"
fil_acc_indent="${dir_acc}/list_indent.md"
fil_acc_emoji="${dir_acc}/table_emoji.md"
fil_acc_kinds="${dir_acc}/list_kinds.md"
fil_acc_prose_quotes="${dir_acc}/quotes.md"
fil_acc_stops="${dir_acc}/heading_stops.md"
fil_acc_fstyle="${dir_acc}/fence_style.md"

fil_bnd_quotes="${dir_bnd}/blockquotes.md"
fil_bnd_fences="${dir_bnd}/nested_fences.md"

fil_nap_quotes="${dir_nap}/blockquotes.md"
fil_nap_fences="${dir_nap}/nested_fences.md"
fil_nap_markers="${dir_nap}/list_markers.md"

fil_rej_anchors="${dir_rej}/anchors.md"
fil_rej_quotes="${dir_rej}/blockquotes.md"
fil_rej_fences="${dir_rej}/nested_fences.md"
fil_rej_sections="${dir_rej}/section_boundaries.md"
fil_rej_spacing="${dir_rej}/spacing.md"
fil_rej_standard="${dir_rej}/standard_section.md"
fil_rej_unclosed="${dir_rej}/unclosed_fence.md"
fil_rej_markers="${dir_rej}/list_markers.md"
fil_rej_indent="${dir_rej}/list_indent.md"
fil_rej_emoji="${dir_rej}/table_emoji.md"
fil_rej_kinds="${dir_rej}/list_kinds.md"
fil_rej_prose_quotes="${dir_rej}/quotes.md"
fil_rej_stops="${dir_rej}/heading_stops.md"
fil_rej_fstyle="${dir_rej}/fence_style.md"

fil_fmt_input="${dir_fmt}/input.md"
fil_fmt_expected="${dir_fmt}/expected.md"
fil_fmt_quotes_input="${dir_fmt}/blockquotes_input.md"
fil_fmt_quotes_expected="${dir_fmt}/blockquotes_expected.md"
fil_fmt_fences_input="${dir_fmt}/nested_fences_input.md"
fil_fmt_fences_expected="${dir_fmt}/nested_fences_expected.md"


# Remove stale outputs so regeneration is idempotent.
rm_files "${dir_fix}" \
    "${fil_acc_anchors}" \
    "${fil_acc_basic}" \
    "${fil_acc_quotes}" \
    "${fil_acc_fences}" \
    "${fil_acc_sections}" \
    "${fil_acc_standard}" \
    "${fil_acc_markers}" \
    "${fil_acc_indent}" \
    "${fil_acc_emoji}" \
    "${fil_acc_kinds}" \
    "${fil_acc_prose_quotes}" \
    "${fil_acc_stops}" \
    "${fil_acc_fstyle}" \
    "${fil_bnd_quotes}" \
    "${fil_bnd_fences}" \
    "${fil_nap_quotes}" \
    "${fil_nap_fences}" \
    "${fil_nap_markers}" \
    "${fil_rej_anchors}" \
    "${fil_rej_quotes}" \
    "${fil_rej_fences}" \
    "${fil_rej_sections}" \
    "${fil_rej_spacing}" \
    "${fil_rej_standard}" \
    "${fil_rej_unclosed}" \
    "${fil_rej_markers}" \
    "${fil_rej_indent}" \
    "${fil_rej_emoji}" \
    "${fil_rej_kinds}" \
    "${fil_rej_prose_quotes}" \
    "${fil_rej_stops}" \
    "${fil_rej_fstyle}" \
    "${fil_fmt_input}" \
    "${fil_fmt_expected}" \
    "${fil_fmt_quotes_input}" \
    "${fil_fmt_quotes_expected}" \
    "${fil_fmt_fences_input}" \
    "${fil_fmt_fences_expected}"

mkdirs "${dir_acc}" "${dir_bnd}" "${dir_nap}" "${dir_rej}" "${dir_fmt}"


# Author every document literally. The delimiter is quoted, so no '$' or
# backtick in a fixture body reaches the shell, and a fixture that is
# deliberately malformed Markdown stays malformed exactly as written.

# Accepted: documents the checker must report nothing about.
cat << 'EOM' > "${fil_acc_anchors}"

# Accepted explicit-anchor fixture
The [explicit target](#explicit-target) resolves exactly once, while the [generated heading target](#generated-heading-target) remains outside `MD.ANCHOR.CANONICAL`.

<br />

<a id="explicit-target"></a>
## Explicit target
The stable explicit ID remains attached to its heading.

<br />

## Generated heading target
This heading intentionally has no explicit anchor.
EOM

cat << 'EOM' > "${fil_acc_basic}"

# Accepted fixture
Introductory prose remains one natural source line.

Items:
- First top-level item.
- Second top-level item.
  + Nested item.
  + Nested peer.

| Name | Value |
| :--- | :---  |
| A    | 界    |

<br />

## Heading-attached table
| Name | Value |
| :--- | :---  |
| B    | C     |

Colon-introduced table:

| Name | Value |
| :--- | :---  |
| D    | E     |

Quoted note:
> The blockquote remains attached.
EOM

cat << 'EOM' > "${fil_acc_quotes}"

# Blockquote acceptance
> First quoted paragraph.
>
> Second quoted paragraph.
>
> > Nested quoted paragraph.
EOM

cat << 'EOM' > "${fil_acc_fences}"

# Nested fence acceptance
````````````markdown
Outer literal content.

`````````text
Shorter same-character run stays literal.
`````````

~~~
Other-character run stays literal.
~~~
````````````
EOM

cat << 'EOM' > "${fil_acc_sections}"

# Accepted section-boundary matrix
The first section contains content.

<br />

## Ordinary section without an anchor
This section contains content.

<br />

<a id="ordinary-with-anchor"></a>
## Ordinary section with an anchor
This section contains content.

<br />

## Contentless parent without anchors
### Direct child without anchors
This child contains content.

<br />

<a id="parent-with-anchor"></a>
## Contentless parent with an anchor
<a id="child-with-anchor"></a>
### Direct child with an anchor
This child contains content.

<br />

## Parent containing content
Real parent content preserves the ordinary separator before its child.

<br />

<a id="child-after-content"></a>
### Child after content
This child contains content.

<br />

## Empty sibling

<br />

<a id="empty-sibling-with-anchor"></a>
## Empty sibling with an anchor

<br />

#### Skipped deeper section after an ordinary boundary
This section contains content.

<br />

## Shallower section
<details>
<summary>Details boundary</summary>
Content.
</details>
<br />

<a id="after-details"></a>
## Section after a details close
The direct break after the close is the complete boundary.
EOM

cat << 'EOM' > "${fil_acc_standard}"

# Fixture standard
This file demonstrates one canonical rule-owner section.

<br />

## Example rule (`EXAMPLE.RULE`)
**Classification:** `deterministic`.

**Scope:** Maintained example input.

The example must retain its canonical structure.

**Automation:** A focused fixture proves the source shape.

**Semantic remainder:** `None`.

**Exceptions:** None.
EOM

# Boundary: documents that sit on a decision edge and must still pass, and
# nonapplicable: documents the rule does not reach at all.
cat << 'EOM' > "${fil_bnd_quotes}"

# Attached heading
> First quoted paragraph.

Introduced:
> Second quoted paragraph.
EOM

cat << 'EOM' > "${fil_bnd_fences}"

# Nested fence boundary
~~~~~~~~~~~~text
````````````
An other-character run of equal length remains literal.
````````````
~~~~~~~~~~~~
EOM

cat << 'EOM' > "${fil_nap_quotes}"

# Literal blockquote
```text
>Literal fenced content.
>>Literal nested content.
```
EOM

cat << 'EOM' > "${fil_nap_fences}"

# Nonapplicable fence-like prose
An inline ````````` run is not a fenced block.
EOM

# Rejected: each document violates the rules named for it in
# 'tests/unit/dev_audit/test_markdown_policy.py' and no others.
cat << 'EOM' > "${fil_rej_anchors}"

# Rejected explicit-anchor fixture
This fixture contains independent anchor defects.

<br />

<a name="malformed"></a>
## Malformed candidate
Content.

<br />

<a id="blank-gap"></a>

## Blank gap
Content.

<br />

<a id="break-gap"></a>
<br />

## Break gap
Content.

<br />

<a id="consecutive"></a>
<a id="consecutive"></a>
## Consecutive and duplicate candidates
Content.

<br />

<a id="distinct-heading-duplicate"></a>
## First distinct heading
Content.

<br />

<a id="distinct-heading-duplicate"></a>
## Second distinct heading
Content.

<br />

<a id="dangling"></a>
EOM

cat << 'EOM' > "${fil_rej_quotes}"

# Blockquote rejection
>First quoted paragraph.
> 
>>Nested quoted paragraph.
EOM

cat << 'EOM' > "${fil_rej_fences}"

# Nested fence rejection
````````````markdown
The outer fence is not closed.

`````````text
A shorter same-character run cannot close it.
`````````
EOM

cat << 'EOM' > "${fil_rej_sections}"

# Rejected section-boundary matrix
Content before a missing ordinary separator.
## Ordinary section without an anchor
Content before another missing ordinary separator.
<a id="ordinary-with-anchor"></a>
## Ordinary section with an anchor

<br />

## Contentless parent without an anchor

<br />

### Direct child with a prohibited separator

<br />

<a id="parent-with-anchor"></a>
## Contentless parent with an anchor

<br />

<a id="child-with-anchor"></a>
### Anchored direct child with a prohibited separator
Content before a doubled ordinary separator.

<br />

<br />

## Ordinary section after doubled breaks
<details>
<summary>Details boundary</summary>
Content.
</details>
<br />

<br />

<a id="after-details"></a>
## Section after a prohibited second details break
EOM

cat << 'EOM' > "${fil_rej_spacing}"
# Rejected spacing fixture

Text after an invalid heading gap.

Items:

- First item.

- Second item.

<br />

## Table with an invalid heading gap

| Name | Value |
| :--- | :---  |
| A    | B     |

Table without its required colon gap:
| Name | Value |
| :--- | :---  |
| C    | D     |

Quoted note:

> Invalid detached blockquote.
EOM

cat << 'EOM' > "${fil_rej_standard}"

# Rejected fixture standard
This file demonstrates noncanonical rule-owner sections.

<br />

## Out-of-order rule (`EXAMPLE.ORDER`)
**Scope:** Maintained example input.

**Classification:** `deterministic`.

The example has every field in the wrong order.

**Automation:** A focused fixture reports the source shape.

**Semantic remainder:** `None`.

**Exceptions:** None.

<br />

## Missing-field rule (`EXAMPLE.MISSING`)
**Classification:** `deterministic`.

The example omits its scope.

**Automation:** A focused fixture reports the source shape.

**Semantic remainder:** `None`.

**Exceptions:** None.
EOM

cat << 'EOM' > "${fil_rej_unclosed}"
# Rejected fence fixture

Example:

```text
missing close
EOM

# Format: input and expected pairs pinning the formatter rewrite. Each expected
# document is also a fixpoint, so the pair proves idempotence as well as the
# rewrite itself.
cat << 'EOM' > "${fil_fmt_input}"
# Formatting fixture
This paragraph is hard
wrapped in source.

Items:
- First.
- Second.

Name | Value
--- | ---:
A | 界

<br />

## Heading table

Name | Value
--- | ---
B | C

Introduced table:
Name | Value
--- | ---
D | E

Quoted note:

> Attached after formatting.
EOM

cat << 'EOM' > "${fil_fmt_expected}"

# Formatting fixture
This paragraph is hard wrapped in source.

Items:
- First.
- Second.

| Name | Value |
| :--- | ---:  |
| A    | 界    |

<br />

## Heading table
| Name | Value |
| :--- | :---  |
| B    | C     |

Introduced table:

| Name | Value |
| :--- | :---  |
| D    | E     |

Quoted note:
> Attached after formatting.
EOM

cat << 'EOM' > "${fil_fmt_quotes_input}"

# Blockquote format
>First.
> 
>>Nested.
EOM

cat << 'EOM' > "${fil_fmt_quotes_expected}"

# Blockquote format
> First.
>
> > Nested.
EOM

cat << 'EOM' > "${fil_fmt_fences_input}"

# Nested format proof

````````````markdown
Literal paragraph one.


Literal paragraph two.
`````````text
## Literal heading

Literal prose
stays split.
`````````
````````````
EOM

cat << 'EOM' > "${fil_fmt_fences_expected}"

# Nested format proof
````````````markdown
Literal paragraph one.


Literal paragraph two.
`````````text
## Literal heading

Literal prose
stays split.
`````````
````````````
EOM

# Accepted: unordered markers that alternate '-', '+', '-' by depth, counted
# through an ordered level, with a literal '*' list kept inside a fence.
cat << 'EOM' > "${fil_acc_markers}"

# List markers
- Top-level item.
  + Child item.
    - Grandchild item.
      + Great-grandchild item.
- Next top-level item.

Ordered parent:
1. First step.
   + Unordered child of an ordered item.
     - Its child.
2. Second step.

Literal example:
```markdown
* A star item inside a fence.
```

A fence and a lazy line inside items:
- Item with code:
  ```bash
  echo hi
  ```
  + Child after the fence.
- Item text
continued lazily.
  + Child after a lazy line.
EOM

# Nonapplicable: thematic breaks built from list-marker characters are not list
# items, whatever their spacing.
cat << 'EOM' > "${fil_nap_markers}"

# Thematic breaks
Text above.

* * *

Text between.

- - -

Text below.
EOM

# Rejected: one marker finding on each list line below the heading.
cat << 'EOM' > "${fil_rej_markers}"

# List markers
* A star at the top level.
- Top-level item.
  - A child that repeats the parent's marker.
    + A grandchild that takes the child's marker.
+ A plus at the top level.
1. Ordered parent.
    - An unordered child of an ordered item.
2. Ordered sibling.
  + Left of the ordered content column, so a new top-level list.

- - -
  + After a thematic break, so a top-level '+'.
EOM

# Accepted: nested items at their parent's content column, which is three
# spaces in under a single-digit ordered marker and four under a multi-digit
# one, and two-space levels under unordered markers.
cat << 'EOM' > "${fil_acc_indent}"

# List indentation
Single-digit ordered parent:
1. One.
   + Child at the content column, three spaces in.
     - Grandchild at its parent’s content column, five spaces in.
2. Two.

A list that starts at 10 cannot interrupt a paragraph.

10. Ten.
    + Child at the content column, four spaces in.
11. Eleven.

Unordered parent:
- Top.
  + Child two spaces in.
EOM

# Rejected: an item off its parent's content column on lines 4, 6, 8, 10, 12,
# and 17, odd on four of them and even on lines 10 and 12.
cat << 'EOM' > "${fil_rej_indent}"

# List indentation
- Top.
   + Three spaces under an unordered parent.
1. One.
     + Five spaces under a single-digit ordered parent.
2. Two.
 + One space, left of the content column, so a new top-level list.
- Top again.
    + Four spaces under an unordered parent.
1. One.
  + Two spaces under '1.', so a new top-level list at column two.

A list that starts at 10 cannot interrupt a paragraph.

10. Ten.
     + Five spaces under a multi-digit ordered parent.
EOM

# Accepted: a blank line between two lists of different types, in both orders
# and after a nested list, separates two lists rather than loosening one.
cat << 'EOM' > "${fil_acc_kinds}"

# List kinds
Bulleted, then numbered:
- First bullet.
- Second bullet.

1. First number.
2. Second number.

Numbered, then bulleted:
1. First number.

- First bullet.
  + Nested bullet.

1. A numbered list after a nested bullet.
EOM

# Rejected: a blank line before a nested list on line 7 and between numbered
# peers on line 10; the blank line between the two lists of different types on
# line 4 is not a fault.
cat << 'EOM' > "${fil_rej_kinds}"

# List kinds
- Bulleted item.

1. A numbered list after a blank line is a new list.

   + A nested list after a blank line loosens its parent.
2. Numbered peer.

3. Numbered peer after a blank line.
EOM

# Accepted: curly quotes in prose, and straight quotes where they are syntax: a
# code span, a fence, a fence inside a blockquote, an HTML tag, a link title,
# an image title, a reference definition, an autolink, and an escaped quote.
cat << 'EOM' > "${fil_acc_prose_quotes}"

# Prose “quotes”
The checker’s ‘single’ and “double” quotes are curly, and `'code'` and `"code"` stay straight.

An inline tag, <abbr title="Binary Alignment Map">BAM</abbr>, keeps its attribute quotes.

See [the guide](https://example.org/guide "A 'title'") and ![a figure](figure.png "Figure \"one\"").

A reference [link][ref] and an autolink <https://example.org/?q='x'>, with an escaped \" quote.

[ref]: https://example.org "Reference 'title'"

Literal example:
```bash
echo "it's straight"
```

> Quoted code:
> ```bash
> printf '%s\n' "it's straight"
> ```

Help text, compared with the help surfaces:

| Parameter | Canonical description |
| :---      | :---                  |
| `pseudo`  | A spec 'A:B'.         |
EOM

# Rejected: a straight quote in prose on lines 2, 3, 5, 9, and 11: a heading, a
# paragraph, a list item, a table cell, and a blockquote.
cat << 'EOM' > "${fil_rej_prose_quotes}"

# A "heading"
The checker's quotes are straight.

- An item with "quotes".

| Name | Meaning |
| :--- | :---    |
| A    | it's    |

> A quote's text.
EOM

# Emoji written as byte escapes, so the recipe itself holds none: a face, a
# heavy check mark followed by the emoji presentation selector, a flag made of
# two regional indicators, and a keycap.
emo_face=$'\xf0\x9f\x98\x80'
emo_check=$'\xe2\x9c\x94\xef\xb8\x8f'
emo_flag=$'\xf0\x9f\x87\xba\xf0\x9f\x87\xb8'
emo_key=$'1\xef\xb8\x8f\xe2\x83\xa3'

# Accepted: text-presentation symbols and a wide character in table cells, an
# emoji in prose, and an emoji in a table inside a fence. These two fixtures
# are written with 'printf', since a quoted heredoc cannot expand the escapes.
printf '%s\n' \
    '' \
    '# Table emoji' \
    '| Mark | Meaning        |' \
    '| :--- | :---           |' \
    '| ✓    | check mark     |' \
    '| ©    | copyright sign |' \
    '| 界   | wide character |' \
    '' \
    "Prose may hold an emoji: ${emo_face}." \
    '' \
    'Literal example:' \
    '```markdown' \
    '| Mark |' \
    '| :--- |' \
    "| ${emo_face} |" \
    '```' \
    > "${fil_acc_emoji}"

# Rejected: an emoji in the table rows on lines 5, 6, 8, and 9.
printf '%s\n' \
    '' \
    '# Table emoji' \
    '| Mark | Meaning |' \
    '| :--- | :--- |' \
    "| ${emo_face} | a picture by default |" \
    "| ${emo_check} | a check mark drawn as a picture |" \
    '| ok | plain text |' \
    "| ${emo_flag} | a flag |" \
    "| ${emo_key} | a keycap |" \
    > "${fil_rej_emoji}"

# Accepted: headings that end without a full stop, including a question, an
# ellipsis left to review, a closing ATX sequence, and a fenced literal.
cat << 'EOM' > "${fil_acc_stops}"

# Heading stops
Opening content.

<br />

## Does a question mark pass?
Yes.

<br />

## An ellipsis is left to review...
Content.

<br />

## A closing sequence ##
Content.

```markdown
## A fenced heading.
```
EOM

# Rejected: a formal heading, a closing ATX sequence, and an informal H7
# heading, each ending in a full stop.
cat << 'EOM' > "${fil_rej_stops}"

# Heading stops.
Opening content.

<br />

## A closing sequence. ##
Content.

<br />

###### Parent section
**An informal heading.**
- Content in a list, which the prose formatter leaves alone.
EOM

# Accepted: backtick fences with info strings, and inner fence lines, of either
# character and without info strings, that are literal content of a longer
# outer fence.
cat << 'EOM' > "${fil_acc_fstyle}"

# Fence style
Shell:
```bash
echo hi
```

Literal output:
```text
done
```

A Markdown example holding fences:
````markdown
```
inner fence with no info string
```
~~~
inner tilde fence
~~~
````
EOM

# Rejected: a tilde fence with an info string, reported on line 4, and a
# backtick fence without one, reported on line 9.
cat << 'EOM' > "${fil_rej_fstyle}"

# Fence style
Tilde:
~~~bash
echo hi
~~~

No label:
```
echo hi
```
EOM


succeed "generated Markdown policy fixtures under ${dir_fix}"
