"""An R-tree - built from scratch - indexes axis-aligned bounding
boxes so a region query only has to descend through the handful of
subtrees whose own minimum bounding rectangle (MBR) overlaps the
query, rather than checking every stored box. Unlike a quadtree,
an R-tree doesn't partition space by fixed geometric rules - it
instead groups nearby boxes together bottom-up, letting the tree's
shape adapt to wherever the data actually is.

## Why insertion chooses the child whose MBR needs the least area
enlargement to include the new box, not an arbitrary child

The whole point of an R-tree's structure is that each node's MBR
stays as tight as possible around what it actually contains, so
that a query can reject a whole subtree by checking one rectangle.
Always choosing the child that would grow *least* to accommodate a
new box is a greedy heuristic that keeps MBRs from inflating faster
than necessary - an arbitrary choice would let MBRs balloon over
many insertions, eventually overlapping so much that almost every
query would have to descend into almost every subtree anyway.

## Why a node that overflows its maximum entry count is split
using Guttman's quadratic algorithm, not an even/arbitrary split

An arbitrary 50/50 split could easily separate two boxes that
belong together (near each other in space) while grouping two
distant boxes into the same node, inflating both resulting MBRs for
no good reason. Quadratic split instead starts from the pair of
entries that would waste the *most* area if forced into the same
group (the clearest sign they belong apart), then assigns every
remaining entry to whichever of the two growing groups it would
enlarge the least - a heuristic that tends to produce two
genuinely spatially-coherent groups instead of an arbitrary cut.

## Why every ancestor's MBR must be recomputed after an insertion
or a split, not just the node that actually changed

A parent's MBR is only meaningful if it's the union of all of its
children's MBRs - if a child's box set changes (through either an
ordinary insertion or being split into two new nodes) but the
parent's stored MBR isn't updated to match, the parent would
understate its own true extent, and a query could then wrongly skip
that whole subtree, missing a box that both is in the subtree and
overlaps the query. `insert` walks back up the path it followed and
recomputes each ancestor's MBR from its children's actual MBRs.
"""

from __future__ import annotations

__all__ = ["RTree"]

_MAX_ENTRIES = 4


def _area(box):
    x1, y1, x2, y2 = box
    return max(0, x2 - x1) * max(0, y2 - y1)


def _union(a, b):
    return (min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3]))


def _boxes_intersect(a, b):
    ax1, ay1, ax2, ay2 = a
    bx1, by1, bx2, by2 = b
    return ax1 <= bx2 and ax2 >= bx1 and ay1 <= by2 and ay2 >= by1


def _enlargement(box, target):
    return _area(_union(box, target)) - _area(box)


class _Entry:
    __slots__ = ("box", "child", "data")

    def __init__(self, box, child=None, data=None):
        self.box = box
        self.child = child
        self.data = data


class _Node:
    __slots__ = ("entries", "is_leaf")

    def __init__(self, is_leaf):
        self.entries = []
        self.is_leaf = is_leaf

    def mbr(self):
        boxes = [entry.box for entry in self.entries]
        result = boxes[0]
        for box in boxes[1:]:
            result = _union(result, box)
        return result


def _quadratic_split(entries):
    best_pair = None
    worst_waste = -1
    for i in range(len(entries)):
        for j in range(i + 1, len(entries)):
            waste = _area(_union(entries[i].box, entries[j].box)) - _area(entries[i].box) - _area(entries[j].box)
            if waste > worst_waste:
                worst_waste = waste
                best_pair = (i, j)

    i, j = best_pair
    group_a = [entries[i]]
    group_b = [entries[j]]
    remaining = [e for k, e in enumerate(entries) if k not in (i, j)]

    mbr_a = entries[i].box
    mbr_b = entries[j].box

    while remaining:
        if len(group_a) + len(remaining) <= _MAX_ENTRIES // 2 + 1:
            group_a.extend(remaining)
            remaining = []
            break
        if len(group_b) + len(remaining) <= _MAX_ENTRIES // 2 + 1:
            group_b.extend(remaining)
            remaining = []
            break

        best_index, best_entry, prefer_a, best_diff = 0, remaining[0], True, None
        for index, entry in enumerate(remaining):
            enlarge_a = _enlargement(mbr_a, entry.box)
            enlarge_b = _enlargement(mbr_b, entry.box)
            diff = abs(enlarge_a - enlarge_b)
            if best_diff is None or diff > best_diff:
                best_diff = diff
                best_index = index
                best_entry = entry
                prefer_a = enlarge_a < enlarge_b

        remaining.pop(best_index)
        if prefer_a:
            group_a.append(best_entry)
            mbr_a = _union(mbr_a, best_entry.box)
        else:
            group_b.append(best_entry)
            mbr_b = _union(mbr_b, best_entry.box)

    return group_a, group_b


class RTree:
    """An R-tree spatial index over axis-aligned bounding boxes."""

    def __init__(self):
        self._root = _Node(is_leaf=True)

    def insert(self, box, data):
        split = self._insert(self._root, box, data)
        if split is not None:
            new_root = _Node(is_leaf=False)
            left, right = split
            new_root.entries = [_Entry(left.mbr(), child=left), _Entry(right.mbr(), child=right)]
            self._root = new_root

    def _insert(self, node, box, data):
        if node.is_leaf:
            node.entries.append(_Entry(box, data=data))
        else:
            best_entry = min(node.entries, key=lambda e: _enlargement(e.box, box))
            split = self._insert(best_entry.child, box, data)
            best_entry.box = best_entry.child.mbr()
            if split is not None:
                left, right = split
                node.entries.remove(best_entry)
                node.entries.append(_Entry(left.mbr(), child=left))
                node.entries.append(_Entry(right.mbr(), child=right))

        if len(node.entries) > _MAX_ENTRIES:
            group_a, group_b = _quadratic_split(node.entries)
            left = _Node(is_leaf=node.is_leaf)
            left.entries = group_a
            right = _Node(is_leaf=node.is_leaf)
            right.entries = group_b
            return left, right

        return None

    def query(self, region):
        """Returns every `(box, data)` item whose bounding box
        intersects `region`."""
        results = []

        def _search(node):
            for entry in node.entries:
                if not _boxes_intersect(entry.box, region):
                    continue
                if node.is_leaf:
                    results.append((entry.box, entry.data))
                else:
                    _search(entry.child)

        _search(self._root)
        return results

    def all_items(self):
        """Returns every item stored in the tree."""
        results = []

        def _walk(node):
            for entry in node.entries:
                if node.is_leaf:
                    results.append((entry.box, entry.data))
                else:
                    _walk(entry.child)

        _walk(self._root)
        return results
