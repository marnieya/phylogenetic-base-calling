#!/usr/bin/env python3
"""Root a Newick tree on one leaf, because tronko-build needs a rooted tree and FastTree and RAxML-NG give
unrooted ones.

The new root sits at the midpoint of the chosen leaf's own branch, so the leaf is the outgroup. For these
databases that leaf is the reference genome, which is the natural outgroup for a SARS-CoV-2 tree.

Internal node labels are dropped by default: both builders write support values there, and a support value
left in place would be read as a taxon name further down the pipeline.
"""

import argparse
import sys


class Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, name="", length=None):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None


def parse_newick(text):
    text = text.strip()
    if text.endswith(";"):
        text = text[:-1]
    pos = 0

    def read_token(stop):
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in stop:
            pos += 1
        return text[start:pos].strip()

    def parse_node():
        nonlocal pos
        node = Node()
        if pos < len(text) and text[pos] == "(":
            pos += 1
            while True:
                child = parse_node()
                child.parent = node
                node.children.append(child)
                if pos < len(text) and text[pos] == ",":
                    pos += 1
                    continue
                if pos < len(text) and text[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"malformed Newick near character {pos}")
        node.name = read_token(",():;")
        if pos < len(text) and text[pos] == ":":
            pos += 1
            value = read_token(",():;")
            node.length = float(value) if value else None
        return node

    root = parse_node()
    return root


def write_newick(node, keep_internal):
    if node.children:
        inner = ",".join(write_newick(c, keep_internal) for c in node.children)
        label = node.name if keep_internal else ""
        out = f"({inner}){label}"
    else:
        out = node.name
    if node.length is not None and node.parent is not None:
        out += f":{node.length:.10g}"
    return out


def reroot(root, leaf):
    """New root at the midpoint of the leaf's branch, with the edges above the leaf reversed."""
    parent = leaf.parent
    if parent is None:
        return root
    half = (leaf.length or 0.0) / 2.0

    new_root = Node()
    parent.children.remove(leaf)
    leaf.length = half
    leaf.parent = new_root
    new_root.children.append(leaf)

    child = new_root            # the node the next one gets attached under
    current = parent
    carried = half              # the length the current node's new edge should take
    while current is not None:
        up = current.parent
        edge = current.length   # length of the edge current -> up, which becomes the next carried length
        current.length = carried
        current.parent = child
        child.children.append(current)
        if up is not None:
            up.children.remove(current)
        child = current
        carried = edge
        current = up

    # The old root has lost one child. With two children it was a rooted tree and is now a redundant node:
    # splice it out, adding its edge to its remaining child so no branch length is invented or lost.
    node = child
    if node is not new_root and len(node.children) == 1:
        only = node.children[0]
        only.length = (only.length or 0.0) + (node.length or 0.0)
        only.parent = node.parent
        node.parent.children.remove(node)
        node.parent.children.append(only)
    return new_root


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tree", required=True)
    p.add_argument("--outgroup", required=True, help="the leaf to root on")
    p.add_argument("--out", required=True)
    p.add_argument("--keep-internal", action="store_true", help="keep internal labels (support values)")
    args = p.parse_args()

    root = parse_newick(open(args.tree).read())

    leaves = {}
    stack = [root]
    while stack:
        node = stack.pop()
        if node.children:
            stack.extend(node.children)
        elif node.name:
            leaves[node.name] = node
    if args.outgroup not in leaves:
        sys.exit(f"outgroup {args.outgroup!r} is not a leaf of {args.tree} ({len(leaves)} leaves)")

    rooted = reroot(root, leaves[args.outgroup])
    with open(args.out, "w") as fh:
        fh.write(write_newick(rooted, args.keep_internal) + ";\n")

    children = len(rooted.children)
    print(f"rooted on {args.outgroup}: {len(leaves)} leaves, {children} children at the root")
    if children != 2:
        sys.exit(f"the root has {children} children, not 2: the tree is not rooted as tronko-build expects")


if __name__ == "__main__":
    main()
