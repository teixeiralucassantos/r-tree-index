# r-tree-index

An R-tree - built entirely from scratch - indexes axis-aligned
bounding boxes so a region query only has to descend through the
handful of subtrees whose own minimum bounding rectangle (MBR)
overlaps the query. Unlike a quadtree, an R-tree doesn't partition
space by fixed geometric rules - it groups nearby boxes together
bottom-up, letting the tree's shape adapt to wherever the data
actually is.

## Decisions worth knowing

- **Insertion chooses the child whose MBR needs the least area
  enlargement to include the new box, not an arbitrary child**:
  keeping MBRs as tight as possible is what lets a query reject a
  whole subtree with one rectangle check - an arbitrary choice
  would let MBRs balloon and overlap until almost every query
  descends into almost every subtree.
- **An overflowing node is split with Guttman's quadratic
  algorithm, not an even/arbitrary split**: it starts from the
  pair of entries that would waste the most area if forced
  together (the clearest sign they belong apart), then assigns
  every remaining entry to whichever growing group it enlarges
  least, tending to produce genuinely spatially-coherent groups.
- **Every ancestor's MBR is recomputed after an insertion or
  split, not just the node that changed**: a parent's MBR is only
  meaningful as the union of its children's MBRs - a stale MBR
  could make a query wrongly skip a subtree that actually overlaps.

## Usage

```python
from r_tree_index import RTree

rt = RTree()
rt.insert(box, data)
results = rt.query(region)
```

## Tests

`pytest` (3 tests, including 20 random scenes with up to 200 items
each, forcing frequent splits) plus an end-to-end demo: 1500 GIS-
style building footprints with a viewport query.

- `test_query_matches_an_independent_brute_force_scan_over_many_random_scenes`
  is the strongest available correctness check - query results are
  compared against an independent brute-force intersection scan
  over every inserted item, across many random scenes and regions.

## Known limitations

- `_MAX_ENTRIES` is a fixed constant (4); a real R-tree tunes this
  per application and dataset size.
- There is no deletion or bulk-loading operation; items can only be
  inserted one at a time, and removing one requires rebuilding the
  tree from the remaining items.
