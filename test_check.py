"""Tests for the command line (check.py) and the Heegaard diagrams (heegaard.py).

Run with ``uv run python -m unittest`` (about half a minute: the diagrams are laid out
with a force-directed relaxation).
"""
import math
import os
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

import check
import heegaard
import neuwirthcheck
import pretzel
import surface
from permutation import Permutation

HERE = os.path.dirname(os.path.abspath(__file__))


def run_cli(*args, cwd=None):
    return subprocess.run([sys.executable, os.path.join(HERE, "check.py")] + list(args),
                          capture_output=True, text=True, cwd=cwd or HERE)


class ParseTests(unittest.TestCase):

    def test_generators_are_inferred(self):
        gens, rels = check.parse_presentation(["BBa", "Ab"])
        self.assertEqual(gens, [["a", "A"], ["b", "B"]])
        self.assertEqual(rels, ["BBa", "Ab"])
        gens, _ = check.parse_presentation(["c", "a", "b"])
        self.assertEqual([g[0] for g in gens], ["a", "b", "c"])

    def test_explicit_generators(self):
        gens, _ = check.parse_presentation(["ab", "ba"], generators="ab")
        self.assertEqual([g[0] for g in gens], ["a", "b"])
        with self.assertRaises(ValueError):
            check.parse_presentation(["ac", "ca"], generators="ab")      # c not declared
        with self.assertRaises(ValueError):
            check.parse_presentation(["aa", "aA"], generators="ab")      # b never occurs

    def test_rejects_bad_input(self):
        with self.assertRaises(ValueError):
            check.parse_presentation(["BBa"])                  # not balanced
        with self.assertRaises(ValueError):
            check.parse_presentation(["a1", "b"])              # not a letter
        with self.assertRaises(ValueError):
            check.parse_presentation([])

    def test_presentation_text(self):
        gens, rels = check.parse_presentation(["BBa", "Ab"])
        self.assertEqual(check.presentation_text(gens, rels), "<a, b | b^-2 a, a^-1 b>")


class CliTests(unittest.TestCase):

    def test_spine(self):
        result = run_cli("BBa", "Ab")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("<a, b | b^-2 a, a^-1 b>", result.stdout)
        self.assertIn("IS the spine", result.stdout)
        self.assertIn("A = (1,4)(2,5)(3,9)(6,8)(7,10)", result.stdout)

    def test_not_a_spine(self):
        result = run_cli("aaBBB", "ABAbab", "-q")
        self.assertEqual(result.returncode, 1)
        self.assertIn("NOT the spine", result.stdout)

    def test_several_components(self):
        # L = 2: the witness includes the permutation F that places the two components
        result = run_cli("AB", "AB")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("L = |<A, C>| = 2", result.stdout)
        self.assertIn("F = (1,4)", result.stdout)
        self.assertIn("|<AC, BC>| = 2 and |<AC, BC, F>| = 1", result.stdout)
        result = run_cli("AB", "AB", "--exhaustive")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("2 of the 4 placements", result.stdout)
        # (ii) holds but no F satisfies (i), with either way of deciding it
        for extra in ([], ["--exhaustive"]):
            result = run_cli("a", "ccB", "A", "-q", *extra)
            self.assertEqual(result.returncode, 1)
            self.assertIn("NOT the spine", result.stdout)

    def test_bad_input(self):
        result = run_cli("BBa")
        self.assertEqual(result.returncode, 2)
        self.assertIn("balanced", result.stderr)

    def test_writes_diagram_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = run_cli("BBa", "Ab", "--heegaard", "--no-open",
                             "--svg", "d.svg", "--tikz", "d.tex", cwd=tmp)
            self.assertEqual(result.returncode, 0, result.stderr)
            for name in ("heegaard-BBa-Ab.html", "d.svg", "d.tex"):
                self.assertTrue(os.path.exists(os.path.join(tmp, name)), name)
            ET.parse(os.path.join(tmp, "d.svg"))       # well-formed XML
            with open(os.path.join(tmp, "d.tex")) as fh:
                self.assertIn("\\begin{tikzpicture}", fh.read())

    def test_no_diagram_without_spine(self):
        # not a spine: there is no Heegaard diagram, and nothing is drawn (L = 1 and L = 3)
        for rels in (["aaBBB", "ABAbab"], ["a", "ccB", "A"]):
            with tempfile.TemporaryDirectory() as tmp:
                result = run_cli(*rels, "--heegaard", "--no-open", "--svg", "d.svg", "--tikz", "d.tex", cwd=tmp)
                self.assertEqual(result.returncode, 1)
                self.assertIn("NOT the spine", result.stdout)
                self.assertIn("No Heegaard diagram", result.stdout)
                self.assertEqual(os.listdir(tmp), [])

    def test_diagram_with_several_components(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = run_cli("ab", "ab", "--heegaard", "--no-open", "--svg", "d.svg", "--planar", cwd=tmp)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("IS the spine", result.stdout)
            self.assertNotIn("WARNING", result.stdout)
            self.assertEqual(sorted(os.listdir(tmp)), ["d.svg", "heegaard-ab-ab.html"])


class DiagramTests(unittest.TestCase):

    CASES = [
        # relators, L, number of regions
        (["BBa", "Ab"], 1, 3),
        (["B", "Ab"], 1, 1),
        (["B", "A"], 2, 2),
        (["BBa", "AbAbb"], 1, 6),
        (["a", "b", "c"], 3, 3),
        (["AB", "AB"], 2, 4),
        (["A", "BAb"], 2, 4),
        (["ab", "c", "c"], 3, 4),
        (["d", "bA", "C", "dc"], 3, 4),
        (["aA", "bB"], 4, 8),
        (["ab", "ab"], 2, 4),
        (["aa", "bb"], 2, 4),
        (["da", "b", "c", "c"], 4, 5),          # a component inside a face of another one
        (["C", "BDb", "c", "a"], 4, 6),         # ... which is a single disk with a loop
    ]

    def _diagram(self, rels):
        gens, rels = check.parse_presentation(rels)
        return heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)

    def test_combinatorics_and_planarity(self):
        for rels, L, regions in self.CASES:
            with self.subTest(rels=rels):
                d = self._diagram(rels)
                self.assertIsNotNone(d)
                self.assertEqual(d.L, L)
                self.assertEqual(len(d.faces), regions)
                self.assertEqual(len(d.arcs), sum(len(w) for w in rels))
                # every sphere: V - E + F = 2
                self.assertEqual(d.euler_characteristics(), [2] * L)
                # the drawing is a planar embedding with the prescribed rotation system
                self.assertEqual(d.crossings(), 0)
                self.assertTrue(d.rotations_ok())
                # the arcs follow the relators: exit dart of a letter, entry dart of the next
                for arc in d.arcs:
                    self.assertEqual(d.Amap[arc["exit"]], arc["entry"])
                # one picture with all the disks, and the disks are visible
                self.assertEqual(sorted(d.layout["centres"]), list(range(2 * d.g)))
                self.assertEqual(sorted(d.layout["edges"]), list(range(len(d.arcs))))
                for r in d.layout["radii"].values():
                    self.assertGreater(r, 0.03)
                # ... in which the components lie as the placement F says
                self.assertEqual(d.drawn_regions(), d.regions)
                # the placement of the components: L - 1 joins, every region has at most one
                # face of each component
                self.assertEqual(sum(len(region) - 1 for region in d.regions), L - 1)
                self.assertEqual(len(d.tube_faces), L - 1 + len(d.regions))
                for region in d.regions:
                    comps = [d.component_of[d.faces[fi][0]] for fi in region]
                    self.assertEqual(len(set(comps)), len(comps))
                # F is the permutation of Neuwirth's algorithm: <AC, BC, F> is transitive
                AC, BC = d.A.right_action_product(d.C), d.B.right_action_product(d.C)
                self.assertEqual(neuwirthcheck.count_orbits_3(AC, BC, d.F), 1)

    def test_pictures_of_several_components(self):
        for rels, L, regions in self.CASES:
            if L == 1:
                continue
            with self.subTest(rels=rels):
                d = self._diagram(rels)
                # one diagram on one sphere: no panels, no marks for regions to be joined
                svg = d.to_svg()
                root = ET.fromstring(svg)
                self.assertEqual(len([el for el in root.iter() if el.tag.endswith("circle") and
                                      el.get("stroke") == "#222"]), 2 * d.g)
                self.assertEqual(len([el for el in root.iter() if el.tag.endswith("rect")]), 1)   # background
                self.assertNotIn("&#8727;", svg)
                tikz = d.to_tikz()
                self.assertEqual(tikz.count("\\draw[disk]"), 2 * d.g)
                self.assertNotIn("\\ast", tikz)
                self.assertNotIn("rectangle", tikz)
                page = d.to_html()
                self.assertIn("F = " + d.F.cycle_string(), page)
                self.assertNotIn("&#8727;", page)

    def _drawn_by_hand(self, d, above, position):
        """Replace the layout of the diagram of <a, b | ab, ab> by a drawing made by hand.

        The diagram has two components, each of them two disks joined by two arcs (an eye).
        position[c] = (x, y, w, h): the disks of the component c are put at (x, y) and
        (x + w, y); the arc that contains the dart above[c] runs above the line through
        them, up to the height h, and the other arc below it."""
        centres, edges = {}, {}
        for c, comp in enumerate(d.components):
            x, y, w, h = position[c]
            left, right = sorted({d.vertex_of[e] for e in comp})
            centres[left], centres[right] = (x, y), (x + w, y)
            for idx, arc in enumerate(d.arcs):
                if arc["exit"] not in comp:
                    continue
                s = 1.0 if above[c] in (arc["exit"], arc["entry"]) else -1.0
                pts = [(x, y), (x + 0.1 * w, y + 0.3 * s * h), (x + 0.25 * w, y + s * h), (x + 0.5 * w, y + s * h),
                       (x + 0.75 * w, y + s * h), (x + 0.9 * w, y + 0.3 * s * h), (x + w, y)]
                edges[idx] = pts if d.vertex_of[arc["exit"]] == left else pts[::-1]
        d.layout = dict(d.layout, centres=centres, edges=edges)

    def test_regions_are_read_off_from_a_drawing(self):
        # The check of the pictures, drawn_regions, is itself checked on drawings made by hand.
        # For <a, b | ab, ab>: A = (1,7)(2,8)(3,5)(4,6) and C = (1,2)(3,4)(5,6)(7,8); the darts
        # 1, 2 lie on the disk a, 3, 4 on b, 5, 6 on a-bar and 7, 8 on b-bar.  The faces (the
        # cycles of e -> A(C(e))) are 0 = {1,8}, 1 = {2,7} on the component of a and b-bar and
        # 2 = {3,6}, 3 = {4,5} on the component of a-bar and b.  The face of a dart is the sector
        # counter-clockwise after it.  The left-hand disk is a in the first component and
        # a-bar in the second; there the upper arc leaves to the upper right and the lower
        # arc to the lower right, so the sector after the dart of the upper arc goes round the
        # outside of the eye and the sector after the dart of the lower arc is its inside:
        #
        #   upper arc     {1,7}  {2,8}  {3,5}  {4,6}
        #   its dart        1      2      5      6       (on the left-hand disk)
        #   outside face    0      1      3      2
        #   inside face     1      0      2      3
        gens, rels = check.parse_presentation(["ab", "ab"])
        d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=60)
        self.assertEqual(d.A.cycle_string(), "(1,7)(2,8)(3,5)(4,6)")
        self.assertEqual(d.faces, [[1, 8], [2, 7], [3, 6], [4, 5]])
        self.assertEqual([d.vertex_darts[v] for v in range(4)], [[1, 2], [5, 6], [3, 4], [7, 8]])
        self.assertEqual([sorted(comp) for comp in d.components], [[1, 2, 7, 8], [3, 4, 5, 6]])
        outside = {1: 0, 2: 1, 3: 3, 4: 2}
        inside = {1: 1, 2: 0, 3: 2, 4: 3}
        big, small, far = (0.0, 0.0, 4.0, 2.0), (1.2, 0.0, 1.6, 0.4), (10.0, 0.0, 4.0, 2.0)
        for first in (1, 2):
            for second in (3, 4):
                with self.subTest(first=first, second=second):
                    # side by side: the two outside faces are one region
                    self._drawn_by_hand(d, (first, second), [big, far])
                    self.assertEqual(d.drawn_regions(), [sorted([outside[first], outside[second]])])
                    # the second eye inside the first one: the inside face of the first and
                    # the outside face of the second
                    self._drawn_by_hand(d, (first, second), [big, small])
                    self.assertEqual(d.drawn_regions(), [sorted([inside[first], outside[second]])])
                    # the first eye inside the second one
                    self._drawn_by_hand(d, (first, second), [small, big])
                    self.assertEqual(d.drawn_regions(), [sorted([outside[first], inside[second]])])
        # The two placements that give a Heegaard diagram are {0, 3} and {1, 2} (Neuwirth's
        # condition (i)): side by side, with the disks a and a-bar on the left, these are the
        # drawings in which the arcs of the darts 1 and 3, the two arcs of the first
        # beta-curve, are both above or both below.
        A, B, C = d.A, d.B, d.C
        AC, BC = A.right_action_product(C), B.right_action_product(C)
        good = []
        for G in neuwirthcheck.all_F(A, C):
            if neuwirthcheck.count_orbits_3(AC, BC, G) == 1:
                good.append(heegaard.HeegaardDiagram(gens, rels, d.p, A, B, C, relax_iterations=60, F=G).regions)
        self.assertEqual(sorted(good), [[[0, 3]], [[1, 2]]])

    def test_the_placement_can_be_given(self):
        gens, rels = check.parse_presentation(["AB", "AB"])
        A, B, C = neuwirthcheck.neuwirth_data(gens, rels)
        p, Ap, F = neuwirthcheck.find_2_spine(A, B, C)
        AC, BC = Ap.right_action_product(C), B.right_action_product(C)
        # a placement is drawn if and only if it gives a Heegaard diagram; then the picture
        # shows that placement
        drawn = set()
        for G in neuwirthcheck.all_F(Ap, C):
            if neuwirthcheck.count_orbits_3(AC, BC, G) == 1:
                d = heegaard.HeegaardDiagram(gens, rels, p, Ap, B, C, relax_iterations=60, F=G)
                self.assertEqual(len(d.regions), 1)
                self.assertEqual(d.drawn_regions(), d.regions)
                self.assertEqual(d.crossings(), 0)
                drawn.add(tuple(d.regions[0]))
            else:
                with self.assertRaises(ValueError):
                    heegaard.HeegaardDiagram(gens, rels, p, Ap, B, C, relax_iterations=60, F=G)
        self.assertEqual(len(drawn), 2)
        # without F the diagram looks for a placement that gives a Heegaard diagram
        d = heegaard.HeegaardDiagram(gens, rels, p, Ap, B, C, relax_iterations=60)
        self.assertEqual(d.F, F)
        # a permutation that does not join the two components is refused
        with self.assertRaises(ValueError):
            heegaard.HeegaardDiagram(gens, rels, p, Ap, B, C, relax_iterations=60,
                                     F=Permutation(list(range(1, len(Ap) + 1))))
        with self.assertRaises(ValueError):
            heegaard.HeegaardDiagram(gens, rels, p, Ap, B, C, relax_iterations=60,
                                     F=Permutation("(1,2)"))

    def test_only_heegaard_diagrams_are_drawn(self):
        # condition (ii) fails: the arcs cannot be drawn on a sphere
        gens, rels = check.parse_presentation(["aaBBB", "ABAbab"])
        A, B, C = neuwirthcheck.neuwirth_data(gens, rels)
        identity = Permutation(list(range(1, len(A) + 1)))
        self.assertFalse(neuwirthcheck.condition_ii(A, C))
        with self.assertRaises(ValueError):
            heegaard.HeegaardDiagram(gens, rels, identity, A, B, C)
        # (ii) holds, (i) fails for L = 1: the beta-curves disconnect the surface
        gens, rels = check.parse_presentation(["a", "abAB"])
        A, B, C = neuwirthcheck.neuwirth_data(gens, rels)
        self.assertEqual(neuwirthcheck.count_orbits(A, C), 1)
        refused = 0
        for p, Ap in neuwirthcheck.configurations(A, C):
            if neuwirthcheck.condition_ii(Ap, C):
                self.assertEqual(neuwirthcheck.count_orbits(Ap.right_action_product(C),
                                                            B.right_action_product(C)), 2)
                with self.assertRaises(ValueError):
                    heegaard.HeegaardDiagram(gens, rels, p, Ap, B, C)
                refused += 1
        self.assertGreater(refused, 0)
        # (ii) holds and no placement satisfies (i), L = 3
        gens, rels = check.parse_presentation(["a", "ccB", "A"])
        A, B, C = neuwirthcheck.neuwirth_data(gens, rels)
        identity = Permutation(list(range(1, len(A) + 1)))
        self.assertTrue(neuwirthcheck.condition_ii(A, C))
        with self.assertRaises(ValueError):
            heegaard.HeegaardDiagram(gens, rels, identity, A, B, C)
        for G in neuwirthcheck.all_F(A, C):
            with self.assertRaises(ValueError):
                heegaard.HeegaardDiagram(gens, rels, identity, A, B, C, F=G)

    def test_not_a_spine_gives_none(self):
        gens, rels = check.parse_presentation(["aaBBB", "ABAbab"])
        self.assertIsNone(heegaard.diagram_for_presentation(gens, rels))

    def test_bundles_partition_the_arcs(self):
        d = self._diagram(["BBa", "AbAbb"])
        comp = d.components[0]
        bundles = d._bundles(comp)
        darts = sorted(e for b in bundles for e in b)
        self.assertEqual(len(darts), len(d.arcs))
        self.assertEqual(sorted({d.edge_of[e] for e in darts}), list(range(len(d.arcs))))
        # the a-b and abar-bbar arcs form 3-strand bundles; the two b-bbar arcs enclose
        # the flowers at a and abar, so they are not parallel
        self.assertEqual(sorted(len(b) for b in bundles), [1, 1, 3, 3])

    def test_outputs(self):
        d = self._diagram(["BBa", "Ab"])
        svg = d.to_svg()
        root = ET.fromstring(svg)
        self.assertTrue(root.tag.endswith("svg"))
        self.assertEqual(len([el for el in root.iter() if el.tag.endswith("circle") and
                              el.get("stroke") == "#222"]), 4)          # the four disks
        html = d.to_html()
        self.assertIn("&lt;a, b | b^-2 a, a^-1 b&gt;", html)
        self.assertIn(r"\mathcal{P} = \langle a, b \mid b^{-2}a, a^{-1}b \rangle", html)   # the heading, for KaTeX
        tikz = d.to_tikz()
        self.assertIn("\\end{tikzpicture}", tikz)
        self.assertEqual(tikz.count("\\draw[disk]"), 4)
        self.assertEqual(tikz.count("\\draw[beta"), 5)
        self.assertEqual(d.presentation_text(latex=True), r"\langle a, b \mid b^{-2}a, a^{-1}b \rangle")


class SurfaceTests(unittest.TestCase):

    def _drawing(self, rels):
        gens, rels = check.parse_presentation(rels)
        d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
        return d, surface.SurfaceDrawing(d)

    def test_strands_match_the_planar_arcs(self):
        for rels in (["BBa", "Ab"], ["BBa", "AbAbb"], ["B", "A"], ["a", "b", "c"], ["AB", "AB"],
                     ["ab", "c", "c"], ["d", "bA", "C", "dc"]):
            with self.subTest(rels=rels):
                d, sd = self._drawing(rels)
                self.assertEqual(len(sd.handles), d.g)
                self.assertEqual(sum(len(h["strands"]) for h in sd.handles), sum(len(w) for w in rels))
                # one ball, whatever the number of components of the diagram: the feet of all
                # the handles lie on it, and its only tubes are the g handles
                centre, radius = sd.ball
                self.assertEqual(sorted(sd.feet), list(range(2 * d.g)))
                for foot in sd.feet.values():
                    self.assertLess(math.dist(foot, centre) + sd.r, radius)
                svg = ET.fromstring(sd.to_svg())
                self.assertEqual(len([el for el in svg.iter() if el.tag.endswith("clipPath")]), d.g)
                self.assertEqual(len([el for el in svg.iter() if el.tag.endswith("circle") and
                                      el.get("fill") == "url(#ball)"]), 1)
                for i, h in enumerate(sd.handles):
                    tube = h["tube"]
                    self.assertEqual(sorted(s["sheet"] for s in h["strands"]), list(range(1, d.prev[i] + 1)))
                    # a strand starts at the point of the foot circle where the planar arc ends,
                    # at both feet, and its twist is a lift of the difference of the two angles
                    for s in h["strands"]:
                        e = [e for e in d.vertex_darts[2 * i] if d.dart_info[e][1] == s["sheet"]][0]
                        for foot, dart, pos in ((2 * i, e, 0.0), (2 * i + 1, d.B(e), math.pi)):
                            phi = s["lift_p"] if pos == 0.0 else s["lift_p"] + s["twist"]
                            x, y = tube.point(pos, phi)
                            cx, cy = sd.feet[foot]
                            ang = sd.dart_angle[dart]
                            self.assertAlmostEqual(x, cx + sd.r * math.cos(ang), places=9)
                            self.assertAlmostEqual(y, cy + sd.r * math.sin(ang), places=9)
                        self.assertTrue(s["runs"])          # (a strand may run entirely behind the tube)
                    # strands keep their cyclic order along the tube: lifted angles increase
                    lifts = [s["lift_p"] for s in h["strands"]]
                    self.assertEqual(lifts, sorted(lifts))
                    ends = [s["lift_p"] + s["twist"] for s in h["strands"]]
                    self.assertEqual(ends, sorted(ends))

    def test_outputs(self):
        d, sd = self._drawing(["BBa", "Ab"])
        root = ET.fromstring(sd.to_svg())
        self.assertTrue(root.tag.endswith("svg"))
        texts = [el.text for el in root.iter() if el.tag.endswith("text") and el.text]
        self.assertEqual(sum(1 for t in texts if t.startswith("\u03b1")), 2)       # alpha_a, alpha_b
        tikz = sd.to_tikz()
        self.assertIn("\\end{tikzpicture}", tikz)
        self.assertEqual(tikz.count("alpha_{"), 2)
        page = d.to_html()
        self.assertIn("cut open along the", page)
        self.assertEqual(page.count("<svg"), 2)


class PretzelTests(unittest.TestCase):

    def test_hoop_geometry(self):
        P = (math.cos(0.4), math.sin(0.4), 0.0)
        Q = (math.cos(2.1), math.sin(2.1), 0.0)
        h = pretzel.Hoop(P, Q, 0.2)
        self.assertLess(math.dist(h.centre(0.0), P), 1e-9)
        self.assertLess(math.dist(h.centre(h.length), Q), 1e-9)
        self.assertAlmostEqual(h.radius(0.0), 0.2)
        self.assertAlmostEqual(h.radius(h.length / 2), h.r)
        for k in range(1, 10):
            s = h.length * k / 10
            for phi in (0.3, 2.0, 4.5):
                p = h.point(s, phi)
                dist, s2 = h.distance(p)
                self.assertAlmostEqual(dist, h.radius(s), places=9)
                self.assertAlmostEqual(s2, s, places=9)
                direction = pretzel._add(p, h.centre(s), -1.0)
                self.assertAlmostEqual((h.angle_of(s, direction) - phi + math.pi) % (2 * math.pi) - math.pi, 0.0, places=9)
        # the hoop lies in the plane of the equator: all of it has z = 0
        self.assertLess(max(abs(h.centre(h.length * k / 20)[2]) for k in range(21)), 1e-9)

    def test_pictures(self):
        for rels, flat in ((["BBa", "Ab"], True), (["B", "Ab"], True), (["aab", "bbA"], None),
                           (["ab", "ab"], None)):          # the last one has two components
            with self.subTest(rels=rels):
                gens, rels = check.parse_presentation(rels)
                d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
                picture = pretzel.Pretzel(d)
                if flat is not None:
                    self.assertEqual(picture.flat, flat)
                self.assertEqual(len(picture.hoops), d.g)
                self.assertEqual(len(picture.alpha), d.g)
                self.assertEqual(sum(len(st) for st in picture.strands), sum(len(w) for w in rels))
                # the beta-curves are closed chains of arcs and strands, one strand per letter,
                # lying on the surface
                for r, pieces in enumerate(picture.beta):
                    self.assertEqual(len(pieces), 2 * len(rels[r]))
                    for a, b in zip(pieces, pieces[1:] + pieces[:1]):
                        self.assertLess(math.dist(a["points"][-1], b["points"][0]), 1e-9)
                    for piece in pieces:
                        for p in piece["points"]:
                            self.assertLess(abs(picture.field(p)), 0.1)
                # each strand twists by at most the allowed amount around its hoop
                for st in picture.strands:
                    for s in st.values():
                        self.assertLessEqual(abs(s["twist"]), pretzel.MAX_TWIST + 0.4)
                # the surface has the right genus
                self.assertEqual(picture.genus(h=0.16), d.g)

    def test_page(self):
        gens, rels = check.parse_presentation(["BBa", "Ab"])
        d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
        page = d.to_html()
        self.assertIn("pretzel-viewer", page)
        self.assertIn("three.module.js", page)
        self.assertIn("cut open along the", page)
        self.assertEqual(page.count("<svg"), 2)          # the fallback drawing and the planar diagram
        # the same page for a diagram with several components
        gens, rels = check.parse_presentation(["ab", "ab"])
        d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
        self.assertEqual(d.L, 2)
        self.assertEqual(d.pretzel().genus(), 2)
        page = d.to_html()
        self.assertIn("pretzel-viewer", page)
        self.assertEqual(page.count("<svg"), 2)
        # genus 4: the drawing of a ball with handles
        gens, rels = check.parse_presentation(["d", "bA", "C", "dc"])
        d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
        self.assertIsNone(d.pretzel())
        page = d.to_html()
        self.assertNotIn("pretzel-viewer", page)
        self.assertEqual(page.count("<svg"), 2)


if __name__ == "__main__":
    unittest.main()
