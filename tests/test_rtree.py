import random

from r_tree_index import RTree


def _boxes_intersect(a, b):
    ax1, ay1, ax2, ay2 = a
    bx1, by1, bx2, by2 = b
    return ax1 <= bx2 and ax2 >= bx1 and ay1 <= by2 and ay2 >= by1


def _brute_force_query(items, region):
    return [(box, data) for box, data in items if _boxes_intersect(box, region)]


class TestRTree:
    def test_all_items_returns_every_inserted_item_with_no_loss_or_duplication(self):
        rt = RTree()
        for i in range(50):
            rt.insert((i, i, i + 1, i + 1), i)
        assert sorted(d for _, d in rt.all_items()) == list(range(50))

    def test_query_matches_an_independent_brute_force_scan_over_many_random_scenes(self):
        """The strongest available correctness check: query results
        are compared against an independent brute-force intersection
        scan over every inserted item, across many random scenes
        (small enough max entries to force frequent splits) and
        random query regions."""
        rng = random.Random(31)
        for _ in range(20):
            rt = RTree()
            items = []
            n = rng.randint(1, 200)
            for i in range(n):
                x = rng.uniform(0, 950)
                y = rng.uniform(0, 950)
                w = rng.uniform(1, 50)
                h = rng.uniform(1, 50)
                box = (x, y, x + w, y + h)
                rt.insert(box, i)
                items.append((box, i))

            assert sorted(d for _, d in rt.all_items()) == sorted(d for _, d in items)

            for _ in range(10):
                qx = rng.uniform(0, 950)
                qy = rng.uniform(0, 950)
                qw = rng.uniform(10, 200)
                qh = rng.uniform(10, 200)
                region = (qx, qy, qx + qw, qy + qh)

                expected = {d for _, d in _brute_force_query(items, region)}
                actual = {d for _, d in rt.query(region)}
                assert expected == actual

    def test_a_region_disjoint_from_every_box_returns_no_results(self):
        rt = RTree()
        rt.insert((10, 10, 20, 20), "a")
        assert rt.query((1000, 1000, 1100, 1100)) == []
