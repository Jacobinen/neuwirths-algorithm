"""Tests for Neuwirth's algorithm when the link graph is disconnected (L > 1): the
placements of its components on the sphere, the permutation F and the verdicts.

Run with ``uv run python -m unittest`` (this file takes about ten seconds).

The verdicts are compared with known answers (among them the second table of the paper,
complexes whose manifold is known, wedges of spines, and the same complex written in
different ways).  Besides, three things are checked independently of each other:

* ``find_F`` decides whether some F satisfies Neuwirth's condition (i) by comparing the
  numbers of orbits of <AC, BC> and <A, C>.  ``find_F(..., exhaustive=True)`` tries every
  placement instead.  The two are compared on every admissible involution of every
  two-generator presentation of total length at most 5 and of a fixed random sample of
  presentations with up to four generators.
* ``placements`` is compared with a direct enumeration of all sets of L - 1 pairs of
  faces that join the components to a tree, and with the formula for their number.
* The number of orbits of <AC, BC> and condition (ii) are recomputed without any
  permutation, from the closed surface made of the two sides of the relator discs.
"""
import itertools
import random
import unittest

import neuwirth as nw
import neuwirthcheck as nc
from permutation import Permutation, PermutationGroup


def presentation(*rels):
    """(gen, rel) in the input format of neuwirthcheck; the generators are the letters
    that occur."""
    letters = sorted({c.lower() for w in rels for c in w})
    return [[c, c.upper()] for c in letters], list(rels)


def configurations(A, C):
    """The reordering permutations p and the admissible involutions A' = p^-1 A p that
    find_2_spine goes through, in the same order."""
    PC = [list(q) for q in nc.first_half(C.to_cycles())]
    for config in nc.stream_permutations_mod_cyclic(PC):
        p = Permutation(nc.bar_reflection([e for block in config for e in block]))
        yield p, p.right_action_product(A).right_action_product(p.inverse())


def small_presentations():
    """All presentations <a, b | r, s> with |r| <= |s| and |r| + |s| <= 5 in which both
    generators occur (words are not assumed to be reduced)."""
    for total in (2, 3, 4, 5):
        for first in range(1, total // 2 + 1):
            for r in itertools.product("aAbB", repeat=first):
                for s in itertools.product("aAbB", repeat=total - first):
                    rels = ["".join(r), "".join(s)]
                    if {c.lower() for w in rels for c in w} == {"a", "b"}:
                        yield presentation(*rels)


def random_presentations(count, seed=2026):
    """A fixed sample of balanced presentations with 2, 3 or 4 generators and relators of
    length at most 4 (not necessarily reduced), with at most 150 configurations."""
    rng = random.Random(seed)
    result = []
    while len(result) < count:
        gens = "abcd"[:rng.choice([2, 3, 3, 4])]
        letters = gens + gens.upper()
        rels = ["".join(rng.choice(letters) for _ in range(rng.randint(1, 4))) for _ in gens]
        if {c.lower() for w in rels for c in w} != set(gens):
            continue
        gen, rel = presentation(*rels)
        configs = 1
        for count_i in nw.prevalences(gen, rel):
            for j in range(1, count_i):
                configs *= j
        if configs <= 150:
            result.append((gen, rel))
    return result


def orbits_of(*perms):
    return PermutationGroup(list(perms)).orbits()


class PlacementTests(unittest.TestCase):

    CASES = [("AB", "AB"), ("A", "BAb"), ("ab", "c", "c"), ("aA", "bB"), ("d", "bA", "C", "dc"),
             ("aa", "bb", "cc"), ("abAB", "c", "dd"), ("BBa", "Ab")]

    def _joinings_by_trees(self, A, C):
        """Every set of L - 1 pairs of faces that joins the components of the link graph to
        a tree, reduced to the partition of the faces that it produces."""
        faces = nc.faces_by_component(A, C)
        L = len(faces)
        all_faces = [face for comp in faces for face in comp]
        partitions = set()
        for tree in itertools.combinations(itertools.combinations(range(L), 2), L - 1):
            # is this set of L - 1 edges a spanning tree of the complete graph on the components?
            reached = {0}
            while True:
                more = {b for a, b in tree if a in reached} | {a for a, b in tree if b in reached}
                if more <= reached:
                    break
                reached |= more
            if len(reached) < L:
                continue
            for pairs in itertools.product(*[[(x, y) for x in faces[a] for y in faces[b]] for a, b in tree]):
                block = {face: frozenset([face]) for face in all_faces}
                for x, y in pairs:
                    union = block[x] | block[y]
                    for face in union:
                        block[face] = union
                partitions.add(frozenset(block.values()))
        return partitions

    def test_placements_are_the_joinings_to_a_tree(self):
        for rels in self.CASES:
            with self.subTest(rels=rels):
                A, B, C = nc.neuwirth_data(*presentation(*rels))
                listed = [frozenset(frozenset(region) for region in placement)
                          for placement in nc.placements(A, C)]
                self.assertEqual(len(listed), len(set(listed)))           # each one once
                self.assertEqual(set(listed), self._joinings_by_trees(A, C))

    def test_number_of_placements(self):
        for rels in self.CASES:
            with self.subTest(rels=rels):
                A, B, C = nc.neuwirth_data(*presentation(*rels))
                faces = nc.faces_by_component(A, C)
                L = len(faces)
                # f_1 ... f_L (f_1 + ... + f_L - L + 1)^(L-2); this is 1 for L = 1
                regions = sum(len(comp) for comp in faces) - L + 1
                expected = 1
                if L > 1:
                    for comp in faces:
                        expected *= len(comp)
                    expected *= regions ** (L - 2)
                placements = list(nc.placements(A, C))
                self.assertEqual(len(placements), expected)
                for placement in placements:
                    self.assertEqual(len(placement), regions)

    def test_F_of_a_placement(self):
        for rels in self.CASES:
            with self.subTest(rels=rels):
                A, B, C = nc.neuwirth_data(*presentation(*rels))
                L = nc.count_orbits(A, C)
                for F in nc.all_F(A, C):
                    # a product of L - 1 transpositions that joins the orbits of <A, C> to a tree
                    self.assertEqual(sum(len(c) - 1 for c in F.to_cycles()), L - 1)
                    self.assertEqual(nc.count_orbits_3(A, C, F), 1)
        A, B, C = nc.neuwirth_data(*presentation("BBa", "Ab"))             # L = 1
        self.assertEqual([list(F) for F in nc.all_F(A, C)], [list(range(1, len(A) + 1))])


class FindFTests(unittest.TestCase):

    def _check_all_configurations(self, gen, rel):
        A, B, C = nc.neuwirth_data(gen, rel)
        L = nc.count_orbits(A, C)
        faces_needed = nc.tcycles(A) - nc.tcycles(C) + 2 * L
        spine = False
        for p, Ap in configurations(A, C):
            AC, BC = Ap.right_action_product(C), B.right_action_product(C)
            # L, and with it the right-hand side of (ii), does not depend on the configuration
            self.assertEqual(nc.count_orbits(Ap, C), L)
            self.assertEqual(nc.condition_ii(Ap, C), nc.tcycles(AC) == faces_needed)
            fast = nc.find_F(Ap, B, C)
            slow = nc.find_F(Ap, B, C, exhaustive=True)
            self.assertEqual(fast is None, slow is None, (rel, list(p)))
            for F in (fast, slow):
                if F is not None:
                    self.assertEqual(nc.count_orbits_3(AC, BC, F), 1)                 # (i)
                    self.assertEqual(nc.count_orbits_3(Ap, C, F), 1)                  # a tree
                    self.assertEqual(sum(len(c) - 1 for c in F.to_cycles()), L - 1)   # L - 1 transpositions
            if nc.condition_ii(Ap, C):
                # the Euler characteristic count: (ii) implies |AC, BC| >= |A, C|
                self.assertGreaterEqual(nc.count_orbits(AC, BC), L)
                self.assertEqual(fast is not None, nc.count_orbits(AC, BC) == L)
                self.assertEqual(nc.spine_witness(Ap, B, C) is not None, fast is not None)
                spine = spine or fast is not None
            else:
                self.assertIsNone(nc.spine_witness(Ap, B, C))
        found = nc.find_2_spine(A, B, C)
        self.assertEqual(found is not None, spine, rel)
        self.assertEqual(nc.find_2_spine(A, B, C, exhaustive=True) is not None, spine, rel)
        if found is not None:
            p, Ap, F = found
            self.assertEqual(Ap, p.right_action_product(A).right_action_product(p.inverse()))
            self.assertTrue(nc.condition_ii(Ap, C))
            self.assertEqual(nc.count_orbits_3(Ap.right_action_product(C), B.right_action_product(C), F), 1)
        return L, spine

    def test_fast_and_exhaustive_search_agree_on_small_presentations(self):
        seen = {}
        for gen, rel in small_presentations():
            L, spine = self._check_all_configurations(gen, rel)
            seen[(L > 1, spine)] = seen.get((L > 1, spine), 0) + 1
        # the family contains spines and non-spines with connected and disconnected link graph
        self.assertEqual(sorted(seen), [(False, False), (False, True), (True, False), (True, True)])

    def test_fast_and_exhaustive_search_agree_on_random_presentations(self):
        with_several_components = 0
        for gen, rel in random_presentations(250):
            L, spine = self._check_all_configurations(gen, rel)
            with_several_components += L > 1
        self.assertGreater(with_several_components, 50)

    def test_one_F_is_not_enough(self):
        # <a, b | a^-1 b^-1, a^-1 b^-1>: a sphere with two points identified, a spine of S^1 x S^2
        A, B, C = nc.neuwirth_data(*presentation("AB", "AB"))
        AC, BC = A.right_action_product(C), B.right_action_product(C)
        self.assertEqual(nc.count_orbits(A, C), 2)
        self.assertTrue(nc.condition_ii(A, C))
        good = [F for F in nc.all_F(A, C) if nc.count_orbits_3(AC, BC, F) == 1]
        self.assertEqual((len(good), len(list(nc.all_F(A, C)))), (2, 4))
        # the F that was used before (one cycle through the last point of every orbit of
        # <A, C>) is one of the two placements that do not work
        former = Permutation("(" + ",".join(str(orbit[-1]) for orbit in orbits_of(A, C)) + ")")
        self.assertEqual(nc.count_orbits_3(A, C, former), 1)
        self.assertEqual(nc.count_orbits_3(AC, BC, former), 2)
        # all F are searched now
        F = nc.find_F(A, B, C)
        self.assertEqual(nc.count_orbits_3(AC, BC, F), 1)
        self.assertTrue(nc.L_More_Than_One_Case(A, B, C))

    def test_the_numbering_of_the_orbits_is_part_of_the_choice(self):
        # <a, b, c | ab, c, c>: the two discs on c form a sphere, and the two ends of the
        # disc ab have to lie on different sides of it.  If the orbits of <A, C> are
        # numbered O_1, O_2, O_3 with the orbit of c last, no product (y_1, x_2)(y_2, x_3)
        # with x_t in O_t and y_t in O_1 u ... u O_t satisfies (i): the first
        # transposition joins the two ends of the disc ab to each other.
        A, B, C = nc.neuwirth_data(*presentation("ab", "c", "c"))
        AC, BC = A.right_action_product(C), B.right_action_product(C)
        O1, O2, O3 = orbits_of(A, C)
        self.assertEqual((len(O1), len(O2), len(O3)), (2, 2, 4))
        size = len(A)

        def product(*transpositions):
            F = list(range(1, size + 1))
            for y, x in transpositions:
                F = [x if v == y else y if v == x else v for v in F]
            return Permutation(F)

        def satisfied(first, second, third):
            return [(y1, x2, y2, x3) for y1 in first for x2 in second for y2 in first + second for x3 in third
                    if nc.count_orbits_3(AC, BC, product((y1, x2), (y2, x3))) == 1]

        self.assertEqual(satisfied(O1, O2, O3), [])
        self.assertTrue(satisfied(O1, O3, O2))
        F = nc.find_F(A, B, C)
        self.assertIsNotNone(F)
        # the F that is found joins each end of the disc ab to the sphere, not to the other end
        for cycle in F.to_cycles(singletons=False):
            self.assertEqual(len(cycle), 2)
            self.assertEqual(len(set(cycle) & set(O3)), 1)


class VerdictTests(unittest.TestCase):

    SPINES = [
        ("a", "b"),                    # S^3
        ("aa", "bb"),                  # RP^3 # RP^3
        ("AB", "AB"),                  # S^1 x S^2; the single F that was tried before fails
        ("A", "BAb"),                  # S^1 x S^2; likewise
        ("ab", "c", "c"),              # S^1 x S^2
        ("d", "bA", "C", "dc"),        # S^1 x S^2
        ("a", "b", "c"),               # S^3
    ]
    NOT_SPINES = [
        ("a", "ccB", "A"),             # (ii) holds for L = 2, but <AC, BC> has 3 orbits
        ("aaBBB", "ABAbab"),           # L = 1, first row of the table in the paper
    ]

    def test_spines(self):
        for rels in self.SPINES:
            with self.subTest(rels=rels):
                A, B, C = nc.neuwirth_data(*presentation(*rels))
                self.assertGreater(nc.count_orbits(A, C), 1)
                self.assertIsNotNone(nc.find_2_spine(A, B, C))
                self.assertIsNotNone(nc.find_2_spine(A, B, C, exhaustive=True))

    def test_not_spines(self):
        for rels in self.NOT_SPINES:
            with self.subTest(rels=rels):
                A, B, C = nc.neuwirth_data(*presentation(*rels))
                self.assertIsNone(nc.find_2_spine(A, B, C))
                self.assertIsNone(nc.find_2_spine(A, B, C, exhaustive=True))
        A, B, C = nc.neuwirth_data(*presentation("a", "ccB", "A"))
        self.assertTrue(nc.condition_ii(A, C))
        self.assertEqual((nc.count_orbits(A, C), nc.count_orbits(A.right_action_product(C),
                                                                 B.right_action_product(C))), (2, 3))

    @staticmethod
    def _is_spine(rels):
        A, B, C = nc.neuwirth_data(*presentation(*rels))
        return nc.find_2_spine(A, B, C) is not None

    def test_verdict_does_not_depend_on_orientations_and_names(self):
        # the same complex with the 1-cells oriented in all possible ways; with a single F
        # the first and the last of these used to come out as "not a spine"
        for rels in (("ab", "ab"), ("aB", "aB"), ("Ab", "Ab"), ("AB", "AB")):
            self.assertTrue(self._is_spine(rels), rels)
        # cyclic rotation and inversion of a relator, inversion and renaming of generators
        # and the order of the relators do not change the complex
        rng = random.Random(1968)
        for gen, rel in random_presentations(200, seed=64):
            expected = self._is_spine(rel)
            letters = [c[0] for c in gen]
            k = rng.randrange(len(rel))
            shift = rng.randrange(len(rel[k]))
            inverted = rng.choice(letters)
            names = letters[:]
            rng.shuffle(names)
            rename = dict(zip(letters + [c.upper() for c in letters], names + [c.upper() for c in names]))
            variants = [
                rel[:k] + [rel[k][shift:] + rel[k][:shift]] + rel[k + 1:],
                rel[:k] + [rel[k][::-1].swapcase()] + rel[k + 1:],
                ["".join(c.swapcase() if c.lower() == inverted else c for c in w) for w in rel],
                ["".join(rename[c] for c in w) for w in rel],
                rel[::-1],
            ]
            for variant in variants:
                self.assertEqual(self._is_spine(variant), expected, (rel, variant))

    def test_wedge_of_two_spines_is_a_spine(self):
        # If K_P and K_Q are spines of M and N, the complex of the two presentations on
        # disjoint generators is their wedge, a spine of the connected sum of M and N.  Its
        # link graph is disconnected, so the placement of the components matters.
        spines = [rel for gen, rel in small_presentations() if sum(len(w) for w in rel) <= 4
                  and self._is_spine(rel)]
        spines += [["a" * k] for k in (1, 2, 3)]                 # S^3, RP^3, L(3,1)
        rng = random.Random(1968)
        for _ in range(150):
            first, second = rng.choice(spines), rng.choice(spines)
            # the generators of the second presentation get the letters after those of the first
            move = {c: "abcd"[len(first) + i] for i, c in enumerate("ab"[:len(second)])}
            move.update({c.upper(): d.upper() for c, d in list(move.items())})
            wedge = first + ["".join(move[c] for c in w) for w in second]
            self.assertTrue(self._is_spine(wedge), wedge)

    def test_second_table_of_the_paper(self):
        # the trivialisation sequence of <a, b | b a b^-1 a^-2, a^-1 b^2 a b^-3>
        table = [
            (["baBAA", "AbbaBBB"], False), (["baBAA", "bbaBBBA"], False), (["baBAA", "abbbABB"], False),
            (["baBAA", "BabbbAB"], False), (["baBAA", "BabbAA"], False), (["bABaa", "BAbbaa"], False),
            (["bABaa", "AbbaaB"], False), (["bABaa", "AbbaBaa"], False), (["bABaa", "abbaB"], False),
            (["bABaa", "abaa"], False), (["bABaa", "AABA"], False), (["bABaa", "BA"], False),
            (["bABaa", "ab"], False), (["AAbaB", "ab"], False), (["AAbaB", "ba"], False),
            (["AAbaa", "ba"], True), (["b", "ba"], True), (["b", "AB"], True), (["b", "A"], True),
            (["b", "a"], True),
        ]
        for rel, expected in table:
            with self.subTest(rel=rel):
                A, B, C = nc.neuwirth_data([["a", "A"], ["b", "B"]], rel)
                self.assertEqual(nc.find_2_spine(A, B, C) is not None, expected)


class TwoSidedSurfaceTests(unittest.TestCase):
    """The conditions recomputed from the relators alone.

    Take two copies (the two sides) of every relator disc and glue them along their edges
    as the cyclic order of the sheets around every 1-cell dictates: the side of the j-th
    sheet that faces the (j+1)-st sheet is glued to the side of the (j+1)-st sheet that
    faces the j-th.  The result is a closed surface S, the boundary of a thickening of
    the complex in which the vertex has been pulled apart into the L components of its
    link.  Its vertices are the faces of the link graph, so chi(S) = |AC| - |A| + |C|
    and (ii) says chi(S) = 2L; its components are the orbits of <AC, BC>.  Placing the L
    components on one sphere joins components of S by L - 1 tubes."""

    def _surface(self, gen, rel, p):
        """(number of components, number of vertices) of S for the configuration p."""
        prev = nw.prevalences(gen, rel)
        n = sum(prev)
        offsets = [sum(prev[:i]) for i in range(len(gen))]
        pairs = [[int(x) for x in pair.split(",")] for pair in nw.admissible(gen, rel)[1:-1].split(")(")]
        pinv = p.inverse()
        # every letter: (generator, sign, sheet number in the configuration p)
        letters = []
        k = 0
        for r, word in enumerate(rel):
            for t, ch in enumerate(word):
                exit_dart = pinv(pairs[k][0])
                k += 1
                i = [c[0] for c in gen].index(ch.lower())
                self.assertEqual(exit_dart > n, ch.islower())       # a letter a leaves through a-bar
                letters.append((r, t, i, 1 if ch.islower() else -1, (exit_dart - 1) % n - offsets[i]))
        sides = {}          # union-find on the sides (relator, +1 or -1)
        corners = {}        # union-find on the corners (relator, side, position)

        def find(table, x):
            table.setdefault(x, x)
            while table[x] != x:
                table[x] = table[table[x]]
                x = table[x]
            return x

        def union(table, x, y):
            table[find(table, x)] = find(table, y)

        for r, word in enumerate(rel):
            for side in (1, -1):
                find(sides, (r, side))
                for t in range(len(word)):
                    find(corners, (r, side, t))
        for i in range(len(gen)):
            sheets = sorted((j, r, t, sign) for (r, t, gi, sign, j) in letters if gi == i)
            self.assertEqual([s[0] for s in sheets], list(range(prev[i])))
            for (j, r1, t1, sign1), (_, r2, t2, sign2) in zip(sheets, sheets[1:] + sheets[:1]):
                # the side of the sheet j that faces the next sheet, and the side of the next
                # sheet that faces the sheet j
                side1, side2 = sign1, -sign2
                union(sides, (r1, side1), (r2, side2))
                # the two ends of the 1-cell: a letter a runs from its start to its end
                start1, end1 = (t1, (t1 + 1) % len(rel[r1]))[::sign1]
                start2, end2 = (t2, (t2 + 1) % len(rel[r2]))[::sign2]
                union(corners, (r1, side1, start1), (r2, side2, start2))
                union(corners, (r1, side1, end1), (r2, side2, end2))
        return (len({find(sides, x) for x in sides}), len({find(corners, x) for x in corners}))

    def test_orbits_and_euler_characteristic(self):
        cases = [presentation(*rels) for rels in (
            ("AB", "AB"), ("A", "BAb"), ("ab", "c", "c"), ("d", "bA", "C", "dc"), ("a", "ccB", "A"),
            ("BBa", "AbAbb"), ("aaBBB", "ABAbab"), ("abAB", "c", "dd"))] + random_presentations(60, seed=7)
        for gen, rel in cases:
            with self.subTest(rel=rel):
                A, B, C = nc.neuwirth_data(gen, rel)
                L = nc.count_orbits(A, C)
                length, g = sum(len(w) for w in rel), len(gen)
                for p, Ap in configurations(A, C):
                    AC, BC = Ap.right_action_product(C), B.right_action_product(C)
                    components, vertices = self._surface(gen, rel, p)
                    self.assertEqual(vertices, nc.tcycles(AC))
                    self.assertEqual(components, nc.count_orbits(AC, BC))
                    euler_characteristic = vertices - length + 2 * g
                    self.assertEqual(euler_characteristic == 2 * L, nc.condition_ii(Ap, C))
                    if euler_characteristic == 2 * L:
                        # components of Euler characteristic at most 2 each
                        self.assertGreaterEqual(components, L)


if __name__ == "__main__":
    unittest.main()
