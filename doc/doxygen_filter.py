#!/usr/bin/env python3
"""Doxygen INPUT_FILTER for ncpalib.

Transforms C++ headers on the fly (without modifying source files on disk) so
that generated user-facing documentation:
  1. Omits declarations marked ``[[deprecated]]`` (and their doc comments).
  2. Strips SFINAE / ``type_traits`` noise from template declarations,
     return types, and class specializations (e.g. ``std::enable_if_t<...>``,
     ``typename = void``, linear-algebra SFINAE macros, and SFINAE-only
     defaulted dummy template parameters).

Preserves exact line counts so Doxygen warnings and source links remain
accurately aligned with the original headers.
"""

import re
import sys
from typing import List, Optional, Tuple


# ---------------------------------------------------------------------------
# Low-level C++ lexer helpers (comment- and string-aware)
# ---------------------------------------------------------------------------

def preserve_lines(text: str) -> str:
    """Return a string of newlines matching the line count of ``text``."""
    return "\n" * text.count("\n")


def build_code_mask(src: str) -> List[bool]:
    """Return a boolean mask that is True for real C++ code characters and
    False inside comments, string literals, character literals, and
    ``#define`` preprocessor directives."""
    n = len(src)
    mask = [True] * n
    i = 0
    while i < n:
        c = src[i]
        nxt = src[i + 1] if i + 1 < n else ""
        # Preprocessor #define directive (including backslash line continuations)
        if c == "#":
            # Check if only horizontal whitespace precedes '#' on this line
            line_start = src.rfind("\n", 0, i) + 1
            if src[line_start:i].strip() == "" and re.match(
                r"#\s*define\b", src[i:]
            ):
                start = i
                while i < n:
                    if src[i] == "\\" and i + 1 < n and src[i + 1] == "\n":
                        i += 2
                    elif (
                        src[i] == "\\"
                        and i + 2 < n
                        and src[i + 1] == "\r"
                        and src[i + 2] == "\n"
                    ):
                        i += 3
                    elif src[i] == "\n":
                        break
                    else:
                        i += 1
                for k in range(start, i):
                    mask[k] = False
                continue
        # Line comment
        if c == "/" and nxt == "/":
            start = i
            i += 2
            while i < n and src[i] != "\n":
                i += 1
            for k in range(start, i):
                mask[k] = False
        # Block comment
        elif c == "/" and nxt == "*":
            start = i
            i += 2
            while i + 1 < n and not (src[i] == "*" and src[i + 1] == "/"):
                i += 1
            i = min(n, i + 2)
            for k in range(start, i):
                mask[k] = False
        # String literal
        elif c == '"':
            start = i
            i += 1
            while i < n:
                if src[i] == "\\" and i + 1 < n:
                    i += 2
                elif src[i] == '"':
                    i += 1
                    break
                else:
                    i += 1
            for k in range(start, i):
                mask[k] = False
        # Character literal
        elif c == "'":
            start = i
            i += 1
            while i < n:
                if src[i] == "\\" and i + 1 < n:
                    i += 2
                elif src[i] == "'":
                    i += 1
                    break
                else:
                    i += 1
            for k in range(start, i):
                mask[k] = False
        else:
            i += 1
    return mask


def find_matching_delim(
    src: str, mask: List[bool], start: int, open_ch: str, close_ch: str
) -> int:
    """Given ``src[start] == open_ch``, return the index of the matching
    ``close_ch`` respecting nesting and comments/strings, or -1 if not found.

    For angle brackets ``<`` / ``>``, ``->`` and parentheses ``(...)`` are
    handled so comparisons like ``(M > 1)`` or ``operator->`` do not close the
    outer angle bracket prematurely.
    """
    n = len(src)
    depth = 0
    paren_depth = 0
    i = start
    is_angle = open_ch == "<" and close_ch == ">"
    while i < n:
        if not mask[i]:
            i += 1
            continue
        ch = src[i]
        if is_angle:
            if ch == "(":
                paren_depth += 1
            elif ch == ")" and paren_depth > 0:
                paren_depth -= 1
            elif paren_depth == 0:
                if ch == "<":
                    # Avoid treating << as nested template open if preceded by operator
                    if i + 1 < n and src[i + 1] == "<":
                        i += 2
                        continue
                    depth += 1
                elif ch == ">":
                    # Ignore -> arrow operator
                    if i > 0 and src[i - 1] == "-":
                        i += 1
                        continue
                    depth -= 1
                    if depth == 0:
                        return i
        else:
            if ch == open_ch:
                depth += 1
            elif ch == close_ch:
                depth -= 1
                if depth == 0:
                    return i
        i += 1
    return -1


def split_top_level_args(text: str) -> List[str]:
    """Split a comma-separated C++ template argument/parameter list at top
    level (respecting ``<...>``, ``(...)``, ``[...]``, ``{...}``, and
    comments/strings)."""
    mask = build_code_mask(text)
    parts: List[str] = []
    start = 0
    angle = paren = bracket = brace = 0
    n = len(text)
    i = 0
    while i < n:
        if not mask[i]:
            i += 1
            continue
        ch = text[i]
        if ch == "(":
            paren += 1
        elif ch == ")" and paren > 0:
            paren -= 1
        elif ch == "[":
            bracket += 1
        elif ch == "]" and bracket > 0:
            bracket -= 1
        elif ch == "{":
            brace += 1
        elif ch == "}" and brace > 0:
            brace -= 1
        elif paren == 0 and bracket == 0 and brace == 0:
            if ch == "<":
                if i + 1 < n and text[i + 1] == "<":
                    i += 2
                    continue
                angle += 1
            elif ch == ">":
                if i > 0 and text[i - 1] == "-":
                    i += 1
                    continue
                if angle > 0:
                    angle -= 1
            elif ch == "," and angle == 0:
                parts.append(text[start:i])
                start = i + 1
        i += 1
    parts.append(text[start:])
    return parts


def find_preceding_docblock(src: str, pos: int) -> Optional[Tuple[int, int]]:
    """If a Doxygen comment block (``/** ... */``, ``/*! ... */``, or
    contiguous ``///`` lines) immediately precedes ``pos`` (separated only by
    whitespace), return its ``(start, end)`` slice; otherwise return ``None``."""
    i = pos
    while i > 0 and src[i - 1] in " \t\r\n":
        i -= 1
    if i >= 2 and src[i - 2 : i] == "*/":
        open_idx = src.rfind("/*", 0, i - 2)
        if open_idx != -1 and (
            src[open_idx : open_idx + 3] in ("/**", "/*!")
        ):
            return (open_idx, i)
        return None
    # Check for contiguous /// lines
    line_end = i
    line_start = src.rfind("\n", 0, line_end) + 1
    if src[line_start:line_end].lstrip().startswith("///"):
        doc_start = line_start
        while doc_start > 0:
            prev_end = doc_start - 1
            prev_start = src.rfind("\n", 0, prev_end) + 1
            if src[prev_start:prev_end].lstrip().startswith("///"):
                doc_start = prev_start
            else:
                break
        return (doc_start, line_end)
    return None


def find_preceding_template_clause(src: str, mask: List[bool], pos: int) -> int:
    """If ``template<...>`` immediately precedes ``pos`` (ignoring whitespace),
    return the start index of ``template``; otherwise return ``pos``."""
    i = pos
    while i > 0 and src[i - 1] in " \t\r\n":
        i -= 1
    if i == 0 or src[i - 1] != ">" or not mask[i - 1]:
        return pos
    # Walk backwards to find matching '<'
    depth = 0
    paren = 0
    j = i - 1
    while j >= 0:
        if not mask[j]:
            j -= 1
            continue
        ch = src[j]
        if ch == ")":
            paren += 1
        elif ch == "(" and paren > 0:
            paren -= 1
        elif paren == 0:
            if ch == ">":
                if j > 0 and src[j - 1] == "-":
                    j -= 1
                    continue
                depth += 1
            elif ch == "<":
                depth -= 1
                if depth == 0:
                    break
        j -= 1
    if j < 0 or depth != 0:
        return pos
    k = j
    while k > 0 and src[k - 1] in " \t\r\n":
        k -= 1
    if k >= 8 and src[k - 8 : k] == "template" and (
        k == 8 or not (src[k - 9].isalnum() or src[k - 9] == "_")
    ):
        return k - 8
    return pos


# ---------------------------------------------------------------------------
# Pass 1: Strip [[deprecated]] declarations (plus preceding docblocks)
# ---------------------------------------------------------------------------

_DEPRECATED_RE = re.compile(r"\[\[\s*deprecated\b")


def strip_deprecated(src: str) -> str:
    """Remove every declaration carrying ``[[deprecated]]`` along with any
    attached ``template<...>`` header and immediately preceding Doxygen
    comment block."""
    while True:
        mask = build_code_mask(src)
        found = None
        for m in _DEPRECATED_RE.finditer(src):
            if mask[m.start()]:
                found = m
                break
        if found is None:
            return src

        attr_start = found.start()
        # Find closing ']]' of the attribute
        i = attr_start + 2
        paren = 0
        attr_end = -1
        while i + 1 < len(src):
            if not mask[i]:
                i += 1
                continue
            if src[i] == "(":
                paren += 1
            elif src[i] == ")" and paren > 0:
                paren -= 1
            elif paren == 0 and src[i] == "]" and src[i + 1] == "]":
                attr_end = i + 2
                break
            i += 1
        if attr_end == -1:
            return src

        # Determine declaration start: look backwards for `class`, `struct`, or
        # `using <ident>` on the same declaration.
        decl_start = attr_start
        back = src[:attr_start].rstrip()
        m_cls = re.search(r"\b(class|struct|enum\s+class|enum)\s*$", back)
        m_using = re.search(
            r"\busing\s+[A-Za-z_][A-Za-z0-9_]*\s*$", back
        )
        if m_cls and mask[m_cls.start()]:
            decl_start = m_cls.start()
        elif m_using and mask[m_using.start()]:
            decl_start = m_using.start()

        # Include preceding template<...> clause(s)
        while True:
            prev = find_preceding_template_clause(src, mask, decl_start)
            if prev == decl_start:
                break
            decl_start = prev

        # Include preceding docblock if present
        doc = find_preceding_docblock(src, decl_start)
        if doc is not None:
            decl_start = doc[0]

        # Scan forward from attr_end to end of declaration (`;` or `{...}` + optional `;`)
        j = attr_end
        paren = bracket = 0
        decl_end = len(src)
        while j < len(src):
            if not mask[j]:
                j += 1
                continue
            ch = src[j]
            if ch == "(":
                paren += 1
            elif ch == ")" and paren > 0:
                paren -= 1
            elif ch == "[":
                bracket += 1
            elif ch == "]" and bracket > 0:
                bracket -= 1
            elif paren == 0 and bracket == 0:
                if ch == ";":
                    decl_end = j + 1
                    break
                if ch == "{":
                    close_brace = find_matching_delim(src, mask, j, "{", "}")
                    if close_brace == -1:
                        decl_end = len(src)
                        break
                    decl_end = close_brace + 1
                    # Consume optional trailing ';' (classes, structs, brace-init vars)
                    k = decl_end
                    while k < len(src) and src[k] in " \t\r\n":
                        k += 1
                    if k < len(src) and src[k] == ";":
                        decl_end = k + 1
                    break
            j += 1

        src = src[:decl_start] + preserve_lines(src[decl_start:decl_end]) + src[decl_end:]


# ---------------------------------------------------------------------------
# Pass 2: Normalize linear-algebra SFINAE macros
# ---------------------------------------------------------------------------

_LA_GENERIC_RE = re.compile(
    r"\bNCPA_LINEARALGEBRA_DECLARE_GENERIC_TEMPLATE(?:_NO_SUPERCLASS)?\s*\("
)
_LA_SPEC_RE = re.compile(
    r"\bNCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE\b"
)
_LA_ENABLE_RE = re.compile(
    r"\b_ENABLE_IF_ELEMENTTYPE_IS_(?:NUMERIC|REAL|COMPLEX)\b"
)


def normalize_linearalgebra_macros(src: str) -> str:
    """Strip empty linear-algebra generic-template macros and normalize the
    specialized-template and enable-if helper macros."""
    # Strip NCPA_LINEARALGEBRA_DECLARE_GENERIC_TEMPLATE*(...);
    while True:
        mask = build_code_mask(src)
        found = None
        for m in _LA_GENERIC_RE.finditer(src):
            if mask[m.start()]:
                found = m
                break
        if found is None:
            break
        open_paren = src.find("(", found.start())
        close_paren = find_matching_delim(src, mask, open_paren, "(", ")")
        if close_paren == -1:
            break
        end = close_paren + 1
        while end < len(src) and src[end] in " \t":
            end += 1
        if end < len(src) and src[end] == ";":
            end += 1
        src = src[: found.start()] + preserve_lines(src[found.start() : end]) + src[end:]

    # Replace NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE
    mask = build_code_mask(src)
    out = []
    last = 0
    for m in _LA_SPEC_RE.finditer(src):
        if mask[m.start()]:
            out.append(src[last : m.start()])
            out.append("template<typename ELEMENTTYPE>")
            last = m.end()
    out.append(src[last:])
    src = "".join(out)

    # Replace _ENABLE_IF_ELEMENTTYPE_IS_* with std::enable_if_t<void>
    mask = build_code_mask(src)
    out = []
    last = 0
    for m in _LA_ENABLE_RE.finditer(src):
        if mask[m.start()]:
            out.append(src[last : m.start()])
            out.append("std::enable_if_t<void>")
            last = m.end()
    out.append(src[last:])
    return "".join(out)


# ---------------------------------------------------------------------------
# Pass 3: Unwrap 2-arg return-type std::enable_if_t<cond, Ret> -> Ret
# ---------------------------------------------------------------------------

_ENABLE_IF_T_RE = re.compile(r"\b(?:std::)?enable_if_t\s*<")
_ENABLE_IF_TYPE_RE = re.compile(r"\btypename\s+(?:std::)?enable_if\s*<")


def is_inside_template_param_list(src: str, mask: List[bool], pos: int) -> bool:
    """Return True if ``pos`` lies inside ``template<...>`` or a class
    specialization's ``<...>`` argument list."""
    # Walk backwards counting unmatched '<'
    angle = 0
    paren = 0
    j = pos - 1
    while j >= 0:
        if not mask[j]:
            j -= 1
            continue
        ch = src[j]
        if ch in ";{}":
            return False
        if ch == ")":
            paren += 1
        elif ch == "(" and paren > 0:
            paren -= 1
        elif paren == 0:
            if ch == ">":
                if j > 0 and src[j - 1] == "-":
                    j -= 1
                    continue
                angle += 1
            elif ch == "<":
                if angle > 0:
                    angle -= 1
                else:
                    # Found enclosing '<': check if preceded by `template` or `class/struct Name`
                    prefix = src[:j].rstrip()
                    if re.search(r"\btemplate$", prefix):
                        return True
                    if re.search(
                        r"\b(?:class|struct)\s+[A-Za-z_][A-Za-z0-9_]*$", prefix
                    ):
                        return True
                    return False
        j -= 1
    return False


def unwrap_return_enable_if(src: str) -> Tuple[str, set]:
    """Unwrap ``std::enable_if_t<cond, Ret>`` (and ``typename std::enable_if<cond, Ret>::type``)
    used as a function return type into ``Ret``.

    Returns ``(new_src, stripped_cond_idents)`` where ``stripped_cond_idents``
    maps line numbers of unwrapped return types to identifiers that appeared in
    the stripped condition (used to detect SFINAE-only dummy template params
    such as ``template<size_t M = N>``).
    """
    unwrapped_lines: dict = {}

    # Unwrap std::enable_if_t<cond, Ret>
    while True:
        mask = build_code_mask(src)
        changed = False
        for m in _ENABLE_IF_T_RE.finditer(src):
            if not mask[m.start()]:
                continue
            if is_inside_template_param_list(src, mask, m.start()):
                continue
            open_idx = src.find("<", m.start())
            close_idx = find_matching_delim(src, mask, open_idx, "<", ">")
            if close_idx == -1:
                continue
            inner = src[open_idx + 1 : close_idx]
            args = split_top_level_args(inner)
            if len(args) != 2:
                continue
            cond_text, ret_text = args[0], args[1].strip()
            # Keep line count exact
            orig_span = src[m.start() : close_idx + 1]
            extra_nl = orig_span.count("\n") - ret_text.count("\n")
            replacement = ret_text + ("\n" * max(0, extra_nl))
            line_no = src.count("\n", 0, m.start()) + 1
            idents = set(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", cond_text))
            unwrapped_lines.setdefault(line_no, set()).update(idents)
            src = src[: m.start()] + replacement + src[close_idx + 1 :]
            changed = True
            break
        if not changed:
            break

    # Unwrap typename std::enable_if<cond, Ret>::type
    while True:
        mask = build_code_mask(src)
        changed = False
        for m in _ENABLE_IF_TYPE_RE.finditer(src):
            if not mask[m.start()]:
                continue
            if is_inside_template_param_list(src, mask, m.start()):
                continue
            open_idx = src.find("<", m.start())
            close_idx = find_matching_delim(src, mask, open_idx, "<", ">")
            if close_idx == -1:
                continue
            after = src[close_idx + 1 :]
            m_type = re.match(r"\s*::\s*type\b", after)
            if not m_type:
                continue
            end_idx = close_idx + 1 + m_type.end()
            inner = src[open_idx + 1 : close_idx]
            args = split_top_level_args(inner)
            if len(args) != 2:
                continue
            cond_text, ret_text = args[0], args[1].strip()
            orig_span = src[m.start() : end_idx]
            extra_nl = orig_span.count("\n") - ret_text.count("\n")
            replacement = ret_text + ("\n" * max(0, extra_nl))
            line_no = src.count("\n", 0, m.start()) + 1
            idents = set(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", cond_text))
            unwrapped_lines.setdefault(line_no, set()).update(idents)
            src = src[: m.start()] + replacement + src[end_idx:]
            changed = True
            break
        if not changed:
            break

    return src, unwrapped_lines


# ---------------------------------------------------------------------------
# Pass 4: Strip SFINAE template parameters & class specialization args
# ---------------------------------------------------------------------------

def is_sfinae_template_param(param: str) -> bool:
    """Return True if a single template parameter is a SFINAE enabler."""
    s = " ".join(param.split())
    if not s:
        return False
    # Unnamed default: `typename = void`, `class = void`, `typename = std::enable_if_t<...>`
    if re.match(r"^(?:typename|class)\s*=\s*(?:void\b|(?:std::)?enable_if)", s):
        return True
    # Named enabler defaulted to void or enable_if: `typename Enabler = void`, `typename Enable = void`
    if re.match(
        r"^(?:typename|class)\s+(?:Enabler|Enable|ENABLER)\s*=\s*(?:void\b|(?:std::)?enable_if)",
        s,
    ):
        return True
    # Unnamed `typename` after real params in out-of-line redeclarations like `template<typename E, typename>`
    if re.match(r"^(?:typename|class)$", s):
        return True
    # Non-type enable_if parameter: `std::enable_if_t<..., int> = 0` or `typename std::enable_if<..., int>::type = 0`
    if re.match(r"^(?:typename\s+)?(?:std::)?enable_if(?:_t)?\s*<", s):
        return True
    return False


def is_sfinae_specialization_arg(arg: str) -> bool:
    """Return True if a class specialization template argument is a SFINAE guard."""
    s = " ".join(arg.split())
    if re.match(r"^(?:typename\s+)?(?:std::)?enable_if(?:_t)?\s*<", s):
        return True
    return False


def extract_defaulted_param_name(param: str) -> Optional[str]:
    """If ``param`` is a defaulted template parameter like ``typename U = T``
    or ``size_t M = N``, return its identifier name (``U``, ``M``); otherwise
    return ``None``."""
    s = " ".join(param.split())
    # Match `typename U = ...`, `class U = ...`, or `<type> M = ...`
    m = re.match(
        r"^(?:typename|class|size_t|std::size_t|int|unsigned|bool)\s+([A-Za-z_][A-Za-z0-9_]*)\s*=",
        s,
    )
    if m:
        return m.group(1)
    return None


def extract_decl_signature_after(src: str, mask: List[bool], pos: int) -> str:
    """Extract the declaration header starting at ``pos`` up to the opening
    ``{``, ``:`` (constructor initializer), or ``;`` (ignoring code inside
    comments/strings)."""
    n = len(src)
    i = pos
    paren = angle = bracket = 0
    chunks = []
    while i < n:
        if not mask[i]:
            i += 1
            continue
        ch = src[i]
        if ch == "(":
            paren += 1
        elif ch == ")" and paren > 0:
            paren -= 1
        elif ch == "[":
            bracket += 1
        elif ch == "]" and bracket > 0:
            bracket -= 1
        elif ch == "<":
            angle += 1
        elif ch == ">" and angle > 0:
            if not (i > 0 and src[i - 1] == "-"):
                angle -= 1
        elif paren == 0 and bracket == 0 and angle == 0:
            if ch in "{;":
                break
            # Constructor initializer list ':' (not '::')
            if ch == ":" and not (
                (i > 0 and src[i - 1] == ":")
                or (i + 1 < n and src[i + 1] == ":")
            ):
                break
        chunks.append(ch)
        i += 1
    return "".join(chunks)


def strip_tparam_from_docblock(doc: str, param_names: List[str]) -> str:
    """Remove ``@tparam <name> ...`` lines from a Doxygen comment block while
    preserving the exact number of newlines."""
    if not param_names:
        return doc
    names_pat = "|".join(re.escape(p) for p in param_names)
    tparam_re = re.compile(rf"^\s*\*?\s*[@\\]tparam\s+(?:{names_pat})\b")
    tag_re = re.compile(r"^\s*\*?\s*[@\\]\w+\b")
    lines = doc.splitlines(keepends=True)
    out = []
    skipping = False
    for line in lines:
        if tparam_re.match(line):
            skipping = True
            # Replace with empty comment line preserving newline
            out.append("\n" if line.endswith("\n") else "")
            continue
        if skipping:
            stripped = line.strip()
            # Stop skipping at next tag, closing */, or blank comment line
            if (
                stripped in ("*", "*/", "")
                or stripped.endswith("*/")
                or tag_re.match(line)
            ):
                skipping = False
                out.append(line)
            else:
                # Continuation line of the stripped @tparam description
                out.append("\n" if line.endswith("\n") else "")
        else:
            out.append(line)
    return "".join(out)


_TEMPLATE_KW_RE = re.compile(r"\btemplate\s*<")


def clean_templates_and_specializations(
    src: str, unwrapped_lines: dict
) -> str:
    """Strip SFINAE parameters from ``template<...>`` clauses, strip dummy
    defaulted SFINAE template parameters (plus their ``@tparam`` doc lines),
    and simplify SFINAE class partial specializations."""
    # First pass: collect class names that have a non-SFINAE primary template
    # definition (with `{`) in this file, so we never collapse a partial
    # specialization onto an existing primary definition (e.g. type traits).
    mask = build_code_mask(src)
    primary_defs = set()
    for m in re.finditer(
        r"\b(?:class|struct)\s+([A-Za-z_][A-Za-z0-9_]*)\s*(?::[^{;]*?)?\{",
        src,
    ):
        if mask[m.start()]:
            primary_defs.add(m.group(1))

    # Count how many SFINAE specializations each class name has in this file
    sfinae_spec_counts: dict = {}
    for m in re.finditer(
        r"\b(?:class|struct)\s+([A-Za-z_][A-Za-z0-9_]*)\s*<", src
    ):
        if not mask[m.start()]:
            continue
        open_idx = src.find("<", m.start())
        close_idx = find_matching_delim(src, mask, open_idx, "<", ">")
        if close_idx == -1:
            continue
        args = split_top_level_args(src[open_idx + 1 : close_idx])
        if any(is_sfinae_specialization_arg(a) for a in args):
            name = m.group(1)
            sfinae_spec_counts[name] = sfinae_spec_counts.get(name, 0) + 1

    # Process template<...> clauses from right to left so offsets stay valid
    matches = [
        m for m in _TEMPLATE_KW_RE.finditer(src) if mask[m.start()]
    ]

    for m in reversed(matches):
        # Recompute local indices safely (everything at/before m.start() is untouched)
        open_idx = src.find("<", m.start())
        close_idx = find_matching_delim(src, mask, open_idx, "<", ">")
        if close_idx == -1:
            continue

        inner = src[open_idx + 1 : close_idx]
        params = split_top_level_args(inner)

        # Check what follows template<...>
        after_start = close_idx + 1
        sig = extract_decl_signature_after(src, mask, after_start)

        # Check if this template is a class/struct definition whose name has a
        # primary definition or multiple SFINAE specializations.
        # Skip whitespace and any inline comments (e.g. trailing `//` after macros)
        # between `template<...>` and `class`/`struct`.
        m_class = re.match(
            r"(?:\s|//[^\n]*|/\*[\s\S]*?\*/)*(class|struct)\s+([A-Za-z_][A-Za-z0-9_]*)\s*(<)?",
            src[after_start:],
        )

        # 1) Separate explicit SFINAE params from real params
        kept_params: List[str] = []
        stripped_sfinae_text: List[str] = []
        for idx, p in enumerate(params):
            # Only strip bare `typename` when it is NOT the sole parameter
            # (e.g. `template<typename> class WithUnits;` stays intact, while
            # `template<typename E, typename> struct EnumMapping` strips the 2nd).
            p_norm = " ".join(p.split())
            if re.match(r"^(?:typename|class)$", p_norm) and len(params) == 1:
                kept_params.append(p)
            elif is_sfinae_template_param(p):
                stripped_sfinae_text.append(p)
            else:
                kept_params.append(p)

        # Check if a return-type enable_if was unwrapped within a few lines after this template
        tpl_end_line = src.count("\n", 0, close_idx) + 1
        unwrapped_idents = set()
        for ln in range(tpl_end_line, tpl_end_line + 5):
            if ln in unwrapped_lines:
                unwrapped_idents.update(unwrapped_lines[ln])

        sfinae_idents = set(unwrapped_idents)
        for st in stripped_sfinae_text:
            sfinae_idents.update(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", st))

        # 2) Drop SFINAE-only dummy defaulted template parameters (e.g.
        #    `typename U = T` or `size_t M = N`) when they were used in the
        #    stripped SFINAE condition and do NOT appear in the declaration
        #    signature (or remaining kept template params).
        dropped_param_names: List[str] = []
        if sfinae_idents:
            sig_idents = set(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", sig))
            final_params: List[str] = []
            for p in kept_params:
                pname = extract_defaulted_param_name(p)
                if (
                    pname is not None
                    and pname in sfinae_idents
                    and pname not in sig_idents
                ):
                    # Also ensure pname isn't referenced by another kept param
                    other_text = " ".join(x for x in kept_params if x is not p)
                    if not re.search(rf"\b{re.escape(pname)}\b", other_text):
                        dropped_param_names.append(pname)
                        continue
                final_params.append(p)
            kept_params = final_params

        # 3) Clean SFINAE class specialization arguments immediately following
        #    `template<...> class Name<..., std::enable_if_t<...>>`
        spec_edit = None
        if m_class and m_class.group(3) == "<":
            cls_kw = m_class.group(1)
            cls_name = m_class.group(2)
            spec_open = after_start + m_class.end() - 1
            spec_close = find_matching_delim(src, mask, spec_open, "<", ">")
            if spec_close != -1:
                spec_inner = src[spec_open + 1 : spec_close]
                spec_args = split_top_level_args(spec_inner)
                has_sfinae_arg = any(
                    is_sfinae_specialization_arg(a) for a in spec_args
                )
                if has_sfinae_arg:
                    clean_args = [
                        a.strip()
                        for a in spec_args
                        if not is_sfinae_specialization_arg(a)
                    ]
                    # Extract template parameter names from kept_params
                    tparam_names = []
                    for kp in kept_params:
                        km = re.search(
                            r"([A-Za-z_][A-Za-z0-9_]*)\s*(?:=.*)?$", kp.strip()
                        )
                        if km:
                            tparam_names.append(km.group(1))

                    # Special case: if a class has multiple SFINAE
                    # specializations (e.g. Interpolator real vs complex),
                    # collapse the floating-point one to primary and turn the
                    # complex one into `Interpolator<std::complex<...>>` if
                    # `is_complex_v` is in the guard.
                    orig_spec_span = src[spec_open : spec_close + 1]
                    if (
                        cls_name not in primary_defs
                        and clean_args == tparam_names
                    ):
                        if sfinae_spec_counts.get(cls_name, 1) > 1 and any(
                            "is_complex" in a for a in spec_args
                        ):
                            # Render as partial specialization for std::complex
                            repl_spec = "<std::complex<T>>"
                            # Keep line count
                            extra_nl = orig_spec_span.count("\n")
                            spec_edit = (
                                spec_open,
                                spec_close + 1,
                                repl_spec + ("\n" * extra_nl),
                            )
                        else:
                            # Collapse `<T, enable_if>` to primary class `Name`
                            spec_edit = (
                                spec_open,
                                spec_close + 1,
                                preserve_lines(orig_spec_span),
                            )
                    elif cls_name not in primary_defs and clean_args:
                        repl_spec = "<" + ", ".join(clean_args) + ">"
                        extra_nl = orig_spec_span.count("\n") - repl_spec.count(
                            "\n"
                        )
                        spec_edit = (
                            spec_open,
                            spec_close + 1,
                            repl_spec + ("\n" * max(0, extra_nl)),
                        )

        # Apply spec_edit first (it is strictly after close_idx)
        if spec_edit is not None:
            s0, s1, srepl = spec_edit
            src = src[:s0] + srepl + src[s1:]

        # Apply template<...> edit if anything changed
        if len(kept_params) != len(params):
            orig_tpl = src[m.start() : close_idx + 1]
            if not kept_params:
                # Entire template<> clause became empty -> remove it completely
                tpl_repl = preserve_lines(orig_tpl)
            else:
                cleaned = ", ".join(" ".join(p.split()) for p in kept_params)
                new_tpl = f"template<{cleaned}>"
                extra_nl = orig_tpl.count("\n") - new_tpl.count("\n")
                tpl_repl = new_tpl + ("\n" * max(0, extra_nl))
            src = src[: m.start()] + tpl_repl + src[close_idx + 1 :]

        # Strip dropped @tparam lines from immediately preceding docblock
        if dropped_param_names:
            doc_span = find_preceding_docblock(src, m.start())
            if doc_span is not None:
                d0, d1 = doc_span
                new_doc = strip_tparam_from_docblock(
                    src[d0:d1], dropped_param_names
                )
                src = src[:d0] + new_doc + src[d1:]

    return src


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def filter_source(src: str) -> str:
    src = strip_deprecated(src)
    src = normalize_linearalgebra_macros(src)
    src, unwrapped_lines = unwrap_return_enable_if(src)
    src = clean_templates_and_specializations(src, unwrapped_lines)
    return src


def main() -> int:
    if len(sys.argv) < 2:
        sys.stderr.write("Usage: doxygen_filter.py <header-file>\n")
        return 1
    path = sys.argv[1]
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        src = fh.read()
    filtered = filter_source(src)
    sys.stdout.write(filtered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
