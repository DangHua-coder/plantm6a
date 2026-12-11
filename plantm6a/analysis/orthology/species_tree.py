"""Register and render OrthoFinder species trees."""

import hashlib
import html
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path


class TreeError(ValueError):
    """Raised when a Newick species tree is invalid or inconsistent."""


@dataclass
class Node:
    name: str = ""
    length: float = 1.0
    children: list = field(default_factory=list)


def parse_newick(text):
    tokens = re.findall(r"\(|\)|,|:|;|[^(),:;\s]+", text.strip())
    if not tokens or tokens[-1] != ";":
        raise TreeError("Newick tree must end with ';'")
    index = 0

    def parse_node():
        nonlocal index
        node = Node()
        if index < len(tokens) and tokens[index] == "(":
            index += 1
            node.children.append(parse_node())
            while index < len(tokens) and tokens[index] == ",":
                index += 1
                node.children.append(parse_node())
            if index >= len(tokens) or tokens[index] != ")":
                raise TreeError("unbalanced Newick parentheses")
            index += 1
            if index < len(tokens) and tokens[index] not in (",", ")", ":", ";"):
                node.name = tokens[index]
                index += 1
        elif index < len(tokens) and tokens[index] not in (",", ")", ":", ";"):
            node.name = tokens[index]
            index += 1
        else:
            raise TreeError("missing Newick node")
        if index < len(tokens) and tokens[index] == ":":
            index += 1
            try:
                node.length = float(tokens[index])
            except (IndexError, ValueError) as exc:
                raise TreeError("invalid Newick branch length") from exc
            index += 1
        return node

    root = parse_node()
    if index >= len(tokens) or tokens[index] != ";" or index != len(tokens) - 1:
        raise TreeError("unexpected tokens after Newick tree")
    return root


def leaf_names(node):
    if not node.children:
        return [node.name]
    values = []
    for child in node.children:
        values.extend(leaf_names(child))
    return values


def find_tree_file(result_dir):
    result_dir = Path(result_dir)
    rooted = result_dir / "Species_Tree" / "SpeciesTree_rooted.txt"
    unrooted = result_dir / "Species_Tree" / "SpeciesTree_unrooted.txt"
    if rooted.is_file() and rooted.stat().st_size:
        return rooted, "rooted"
    if unrooted.is_file() and unrooted.stat().st_size:
        return unrooted, "unrooted"
    raise TreeError("no rooted or unrooted OrthoFinder species tree found in {}".format(result_dir))


def register_species_tree(result_dir, output_dir, expected_taxa=None):
    source, tree_type = find_tree_file(result_dir)
    text = source.read_text().strip()
    root = parse_newick(text)
    leaves = leaf_names(root)
    if len(leaves) != len(set(leaves)):
        raise TreeError("species tree contains duplicate leaves")
    if expected_taxa is not None and sorted(leaves) != sorted(expected_taxa):
        raise TreeError("species tree taxa do not match prepared taxa: expected {}; found {}".format(",".join(sorted(expected_taxa)), ",".join(sorted(leaves))))
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    target = output_dir / "species_tree.nwk"
    shutil.copyfile(source, target)
    checksum = hashlib.sha256(target.read_bytes()).hexdigest()
    metadata = output_dir / "species_tree.tsv"
    metadata.write_text("tree_type\tsource\toutput\tsha256\ttaxa\n{}\t{}\t{}\t{}\t{}\n".format(tree_type, source.resolve(), target.resolve(), checksum, ",".join(leaves)))
    return {"source": source, "tree": target, "metadata": metadata, "tree_type": tree_type, "taxa": leaves}


def _layout(root):
    leaves = leaf_names(root)
    y_by_name = {name: 40 + index * 28 for index, name in enumerate(leaves)}
    positions = {}

    def walk(node, depth):
        x = 40 + depth * 130
        if node.children:
            child_positions = [walk(child, depth + 1) for child in node.children]
            y = sum(value[1] for value in child_positions) / len(child_positions)
        else:
            y = y_by_name[node.name]
        positions[id(node)] = (x, y)
        return x, y

    walk(root, 0)
    return positions, leaves


def plot_species_tree(input_path, output_dir):
    input_path = Path(input_path)
    root = parse_newick(input_path.read_text())
    positions, leaves = _layout(root)
    width = 220 + max(1, _max_depth(root)) * 130
    height = max(100, 70 + len(leaves) * 28)
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">'.format(width, height, width, height), '<rect width="100%" height="100%" fill="white"/>']

    def draw(node):
        x, y = positions[id(node)]
        if node.children:
            child_y = [positions[id(child)][1] for child in node.children]
            lines.append('<line x1="{0}" y1="{1}" x2="{0}" y2="{2}" stroke="black"/>'.format(x, min(child_y), max(child_y)))
            for child in node.children:
                cx, cy = positions[id(child)]
                lines.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="black"/>'.format(x, cy, cx, cy))
                draw(child)
        else:
            lines.append('<text x="{}" y="{}" font-family="sans-serif" font-size="13" dominant-baseline="middle">{}</text>'.format(x + 8, y, html.escape(node.name)))

    draw(root)
    lines.append("</svg>\n")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / "species_tree.svg"
    output.write_text("\n".join(lines))
    return output


def _max_depth(node):
    return 0 if not node.children else 1 + max(_max_depth(child) for child in node.children)
