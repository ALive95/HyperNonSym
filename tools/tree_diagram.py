"""Selected word trees as Mermaid and dependency-free LaTeX vector drawings."""

from itertools import groupby
import re


def word_latex(word):
    factors = [r"B^{s}"]
    for letter, group in groupby(word):
        power = len(list(group))
        base = "A" if letter == "A" else r"B^{a}"
        if power > 1:
            base = (base if letter == "A" else "(" + base + ")") + f"^{{{power}}}"
        factors.append(base)
    return "".join(factors)


def mermaid_tree(nodes):
    ids = {node.word: f"n{i}" for i, node in enumerate(nodes)}
    lines = ["```mermaid", "flowchart TD"]
    for node in nodes:
        label = " ".join(["Bˢ"] + ["A" if letter == "A" else "Bᵃ" for letter in node.word])
        lines.append(f'    {ids[node.word]}["{label}"]')
    for node in nodes:
        for child in node.children:
            label = "A" if child.word[-1] == "A" else "Bᵃ"
            lines.append(f"    {ids[node.word]} -- {label} --> {ids[child.word]}")
    return "\n".join(lines + ["```"])


def mermaid_words(lines):
    """Read only our generated declarations; no executable diagram content."""
    words = []
    for line in lines:
        match = re.fullmatch(r'\s*n\d+\["Bˢ((?: (?:A|Bᵃ))*)"\]\s*', line)
        if match:
            words.append(tuple("Ba" if token == "Bᵃ" else token for token in match[1].split()))
    if not words or () not in words:
        raise ValueError("The report tree must contain a Bs root.")
    return words


def tree_layout(words):
    """Pack subtree bounds, preserving a left A edge and a right Ba edge."""
    words = set(words)
    if () not in words or any(word and word[:-1] not in words for word in words):
        raise ValueError("Every tree node must have its parent, including the Bs root.")

    def half_width(word):
        return (8 + sum(4 if letter == "A" else 6 for letter in word)) / 2

    def place(word):
        children = [word + (letter,) for letter in ("A", "Ba") if word + (letter,) in words]
        positions = {word: (0.0, len(word))}
        if len(children) == 1:
            child = children[0]
            offsets = [-12.0 if child[-1] == "A" else 12.0]
            subtrees = [place(child)]
        elif len(children) == 2:
            subtrees = [place(child) for child in children]
            left_max = max(x + half_width(w) for w, (x, depth) in subtrees[0].items())
            right_min = min(x - half_width(w) for w, (x, depth) in subtrees[1].items())
            offsets = [-6 - left_max, 6 - right_min]
            midpoint = sum(offsets) / 2
            offsets = [offset - midpoint for offset in offsets]
        else:
            return positions
        for subtree, offset in zip(subtrees, offsets):
            positions.update({w: (x + offset, depth) for w, (x, depth) in subtree.items()})
        return positions

    return place(())


def tree_picture(words):
    """Native picture/qbezier output keeps the PDF vector and needs no TikZ."""
    positions = tree_layout(words)
    min_x = min(x - (8 + 6 * len(word)) / 2 for word, (x, depth) in positions.items())
    max_x = max(x + (8 + 6 * len(word)) / 2 for word, (x, depth) in positions.items())
    height = max(depth for x, depth in positions.values()) * 20 + 12
    width = max_x - min_x + 8
    points = {word: (x - min_x + 4, height - 6 - depth * 20)
              for word, (x, depth) in positions.items()}
    lines = [r"\setlength{\unitlength}{1mm}", rf"\begin{{picture}}({width:.2f},{height:.2f})"]
    for word, (x, y) in points.items():
        if word:
            px, py = points[word[:-1]]
            lines.append(rf"\qbezier({px:.2f},{py - 3:.2f})"
                         rf"({(px + x) / 2:.2f},{(py + y) / 2:.2f})({x:.2f},{y + 3:.2f})")
    for word, (x, y) in points.items():
        lines.append(rf"\put({x:.2f},{y:.2f}){{\makebox(0,0){{$\displaystyle {word_latex(word)}$}}}}")
    lines.append(r"\end{picture}")
    return "\n".join(lines)
