"""Tests for the command line (check.py) and the Heegaard diagrams (heegaard.py).

Run with ``uv run python -m unittest`` (about half a minute: the diagrams are laid out
with a force-directed relaxation).
"""
import importlib.util
import math
import os
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

import bouquet
import check
import heegaard
import neuwirthcheck
import pretzel
import surface
from permutation import Permutation

HERE = os.path.dirname(os.path.abspath(__file__))
PYVISTA = importlib.util.find_spec("pyvista") is not None      # only with `uv run --group show ...`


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

    @unittest.skipIf(PYVISTA, "PyVista is installed")
    def test_window_needs_pyvista(self):
        # said at once, before the search for a spine, with the way to get it
        for option in (["--show"], ["--png", "d.png"]):
            result = run_cli("BBa", "Ab", *option)
            self.assertEqual(result.returncode, 2)
            self.assertIn("needs PyVista", result.stderr)
            self.assertIn("uv run --group show", result.stderr)
            self.assertNotIn("spine", result.stdout)

    @unittest.skipUnless(PYVISTA, "needs PyVista: uv run --group show python -m unittest")
    def test_writes_the_picture_in_space(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = run_cli("BBa", "Ab", "--png", "d.png", cwd=tmp)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Wrote d.png", result.stdout)
            with open(os.path.join(tmp, "d.png"), "rb") as fh:
                self.assertEqual(fh.read(8), b"\x89PNG\r\n\x1a\n")
            # genus 4: there is no picture in space, which is said and is not an error
            result = run_cli("d", "bA", "C", "dc", "--png", "e.png", cwd=tmp)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("No picture in space", result.stdout)
            self.assertFalse(os.path.exists(os.path.join(tmp, "e.png")))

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

    def test_shows_itself_in_a_notebook(self):
        d = self._diagram(["BBa", "Ab"])
        for drawing in (d, surface.SurfaceDrawing(d)):
            svg = drawing._repr_svg_()
            self.assertTrue(svg.startswith("<svg"))               # no XML declaration: it goes into a page
            self.assertTrue(ET.fromstring(svg).tag.endswith("svg"))
            self.assertEqual(svg, drawing.to_svg(standalone=False))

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
        for rels, flat, mesh in (
                (["BBa", "Ab"], True, 0.16), (["B", "Ab"], True, 0.16), (["aab", "bbA"], None, 0.16),
                (["BBa", "AbAbb"], False, 0.16),      # the hoops stand up: the disks are not in convex position
                (["c", "bb", "abb"], False, 0.16),    # a short hoop: a curve goes round a narrow part
                (["ab", "c", "c"], False, 0.1),       # feet of two hoops next to each other, and a small hole
                (["ab", "ab"], None, 0.16)):          # two components
            with self.subTest(rels=rels):
                gens, rels = check.parse_presentation(rels)
                d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
                picture = pretzel.Pretzel(d)
                if flat is not None:
                    self.assertEqual(picture.flat, flat)
                self.assertEqual(len(picture.hoops), d.g)
                self.assertEqual(len(picture.alpha), d.g)
                self.assertEqual(sum(len(st) for st in picture.strands), sum(len(w) for w in rels))
                # the beta-curves are closed chains of arcs and strands, one strand per letter
                for r, pieces in enumerate(picture.beta):
                    self.assertEqual(len(pieces), 2 * len(rels[r]))
                    for a, b in zip(pieces, pieces[1:] + pieces[:1]):
                        self.assertLess(math.dist(a["points"][-1], b["points"][0]), 1e-9)
                # They rest on the surface like wires: their centre lines run at the height
                # LIFT outside the surface as it is drawn, at the points and between them
                # (the viewer draws a tube of radius TUBE around a spline through the
                # points), so that no part of a curve is hidden under the surface.  (The
                # height is measured to first order, which is a little off where the
                # surface is strongly curved.)
                self.assertGreater(pretzel.LIFT, 0.75 * pretzel.TUBE)
                for curve in picture.alpha:
                    for p in curve["points"]:
                        self.assertAlmostEqual(picture.height(p), pretzel.LIFT, delta=0.2 * pretzel.LIFT)
                for pieces in picture.beta:
                    closed = [p for piece in pieces for p in piece["points"][:-1]]
                    for p, q in zip(closed, closed[1:] + closed[:1]):
                        self.assertAlmostEqual(picture.height(p), pretzel.LIFT, delta=0.2 * pretzel.LIFT)
                        self.assertLess(math.dist(p, q), 1.6 * pretzel.SPACING)
                        middle = tuple((x + y) / 2 for x, y in zip(p, q))
                        self.assertGreater(picture.height(middle), 0.7 * pretzel.LIFT)
                    # ... and they are smooth: measured in the tangent plane of the surface,
                    # a curve never turns by more than 30 degrees from one point to the next
                    # (before the curves were smoothed there were turns of more than 150)
                    for a, b, c in zip(closed[-1:] + closed[:-1], closed, closed[1:] + closed[:1]):
                        n = pretzel._unit(picture.gradient(b))
                        u, v = pretzel._add(b, a, -1.0), pretzel._add(c, b, -1.0)
                        u = pretzel._unit(pretzel._add(u, n, -pretzel._dot(u, n)))
                        v = pretzel._unit(pretzel._add(v, n, -pretzel._dot(v, n)))
                        turn = math.degrees(math.acos(max(-1.0, min(1.0, pretzel._dot(u, v)))))
                        self.assertLess(turn, 30.0)
                # The smoothing has not changed the curves: the curve of a relator passes
                # the belt of a hoop once for every letter of that generator ...
                closed = [[p for piece in pieces for p in piece["points"][:-1]] for pieces in picture.beta]
                for r, curve in enumerate(closed):
                    for i, hoop in enumerate(picture.hoops):
                        side = []
                        for p in curve:
                            dist, s = hoop.distance(p)
                            on_hoop = dist < 1.5 * hoop.r and 0.2 < s / hoop.length < 0.8
                            side.append((s > hoop.length / 2) if on_hoop else None)
                        passages = sum(1 for x, y in zip(side, side[1:] + side[:1])
                                       if x is not None and y is not None and x != y)
                        self.assertEqual(passages, sum(1 for letter in rels[r] if letter in gens[i]))
                # ... and the curves do not meet: a point of a curve is further than two
                # radii of the curves from every segment of a curve, except from those
                # near it on its own curve (less than 0.2 along it; so that they are not
                # drawn into each other either; two segments that cross would have an
                # end closer than that to the other one)
                for c, curve in enumerate(closed):
                    length = sum(math.dist(p, q) for p, q in zip(curve, curve[1:] + curve[:1]))
                    next_to = math.ceil(0.2 * len(curve) / length)
                    for i, p in enumerate(curve):
                        for c2, other in enumerate(closed):
                            for j, (a, b) in enumerate(zip(other, other[1:] + other[:1])):
                                if c2 == c and min((i - j) % len(curve), (j + 1 - i) % len(curve)) <= next_to:
                                    continue
                                if abs(p[0] - a[0]) > 0.2 or abs(p[1] - a[1]) > 0.2 or abs(p[2] - a[2]) > 0.2:
                                    continue
                                self.assertGreater(pretzel._point_segment(p, a, b)[0], 2 * pretzel.TUBE)
                # each strand twists by at most the allowed amount around its hoop
                for st in picture.strands:
                    for s in st.values():
                        self.assertLessEqual(abs(s["twist"]), pretzel.MAX_TWIST + 0.4)
                # the surface has the right genus
                self.assertEqual(picture.genus(h=mesh), d.g)

    def test_curves_are_tidied(self):
        # a circle of radius 1 with 60 points, as a closed curve of three pieces
        circle = [(math.cos(2 * math.pi * k / 60), math.sin(2 * math.pi * k / 60), 0.0) for k in range(60)]

        def with_way_round(far):
            # after the point 10 the curve goes out by ``far``, comes back and goes on
            x, y, z = circle[10]
            out = [(x * (1 + far * t), y * (1 + far * t), 0.005 * k) for k, t in enumerate((0.5, 1.0, 0.5, 0.0), 1)]
            return circle[:11] + out + circle[11:]

        # a spike is taken out; the piece that began on it begins where it began
        points, starts = pretzel.Pretzel._untangled(with_way_round(0.1), [0, 12, 40])
        self.assertEqual(points, circle)
        self.assertEqual(starts, [0, 10, 36])
        # a way round that is wider than KNOT is not a knot (it may go round a hoop)
        wide = with_way_round(3 * pretzel.KNOT)
        self.assertEqual(pretzel.Pretzel._untangled(wide, [0, 12, 40]), (wide, [0, 12, 40]))
        # even distances along the curve; the pieces begin at the nearest points
        points, starts = pretzel.Pretzel._even(circle[:20] + circle[20::4], [0, 20, 25])
        steps = [math.dist(p, q) for p, q in zip(points, points[1:] + points[:1])]
        self.assertLess(max(steps), pretzel.SPACING)
        self.assertLess(max(steps) - min(steps), 0.05 * pretzel.SPACING)
        self.assertEqual(starts[0], 0)
        self.assertLess(math.dist(points[starts[1]], circle[20]), pretzel.SPACING)
        self.assertLess(math.dist(points[starts[2]], circle[40]), pretzel.SPACING)
        # a short curve gets 24 points at least, and every piece a segment
        points, starts = pretzel.Pretzel._even([(0.1 * p[0], 0.1 * p[1], 0.0) for p in circle], [0, 1, 2, 59])
        self.assertEqual(len(points), 24)
        self.assertEqual(starts, [0, 1, 2, 23])

    def test_hoops_keep_apart(self):
        # in <a, b, c | ab, c, c> a foot of the hoop of a lies next to a foot of the hoop
        # of b; at their usual thickness the two hoops would grow together above the
        # feet, and the curve that passes from one to the other would be buried there
        gens, rels = check.parse_presentation(["ab", "c", "c"])
        picture = pretzel.Pretzel(heegaard.diagram_for_presentation(gens, rels, relax_iterations=120))
        a, b = picture.hoops[0], picture.hoops[1]
        near = min(math.dist(p, q) for p in (a.P, a.Q) for q in (b.P, b.Q))
        self.assertLess(near, 2 * pretzel.FAT)
        self.assertLess(a.r + b.r + 2 * pretzel.BLEND, near)
        for k in range(1, 40):
            p = a.centre(a.length * k / 40)
            self.assertGreater(b.distance(p)[0], a.r + b.r + 2 * pretzel.BLEND)

    def test_arrows_show_the_direction_of_the_relators(self):
        for rels in (["BBa", "Ab"], ["aab", "bbA"], ["c", "bb", "abb"], ["ab", "ab"]):
            with self.subTest(rels=rels):
                gens, rels = check.parse_presentation(rels)
                d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
                picture = pretzel.Pretzel(d)

                def drawn(p):
                    return (p[0], p[1], p[2] * pretzel.FLAT)

                arrows = picture.arrows()
                for r, pieces in enumerate(picture.beta):
                    # The curve of a relator runs as the relator is read.  Its pieces are an
                    # arc and a strand for every letter; the strand of the letter a runs
                    # along the hoop of a from the foot at the disk a to the one at the
                    # disk a-bar, and the strand of the letter A the other way
                    strands = [piece for piece in pieces if piece["kind"] == "strand"]
                    self.assertEqual(len(strands), len(rels[r]))
                    for j, piece in enumerate(strands):
                        letter = rels[r][(j + 1) % len(rels[r])]      # the first arc leaves the first letter
                        i = piece["generator"]
                        self.assertIn(letter, gens[i])
                        hoop = picture.hoops[i]
                        first, last = (hoop.distance(p)[1] for p in (piece["points"][1], piece["points"][-2]))
                        self.assertEqual(first < last, letter == gens[i][0])
                    # the arrow heads lie on the curve and point the way its points go
                    mine = [(point, direction) for rel, point, direction in arrows if rel == r]
                    self.assertGreaterEqual(len(mine), 1)
                    curve = [drawn(p) for piece in pieces for p in piece["points"][:-1]]
                    for point, direction in mine:
                        self.assertAlmostEqual(math.hypot(*direction), 1.0)
                        k = min(range(len(curve)), key=lambda k: math.dist(curve[k], point))
                        self.assertLess(math.dist(curve[k], point), 1e-9)
                        along = pretzel._add(curve[(k + 1) % len(curve)], curve[k - 1], -1.0)
                        self.assertGreater(pretzel._dot(direction, pretzel._unit(along)), 0.99)
                    # one on every piece that is long enough for it, also on the strands
                    for piece in pieces:
                        points = [drawn(p) for p in piece["points"]]
                        length = sum(math.dist(p, q) for p, q in zip(points, points[1:]))
                        on_it = sum(1 for point, direction in mine if point in points[1:-1])
                        if length >= 3 * pretzel.ARROW:
                            self.assertEqual(on_it, 1)
                # the web page draws the same arrow heads
                self.assertEqual(len(picture.scene()["arrows"]), len(arrows))

    def test_window_of_its_own(self):
        gens, rels = check.parse_presentation(["BBa", "Ab"])
        d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
        picture = d.pretzel()
        self.assertEqual([(letter, subscript) for letter, subscript, point, colour in picture.labels()],
                         [("alpha", "a"), ("alpha", "b"), ("beta", "1"), ("beta", "2")])
        self.assertEqual([r for r, point in picture.basepoints()], [0, 1])
        # genus 4 has no picture in space, so there is nothing to show (PyVista or not)
        gens, rels = check.parse_presentation(["d", "bA", "C", "dc"])
        with self.assertRaises(ValueError):
            heegaard.diagram_for_presentation(gens, rels, relax_iterations=120).show()
        if not PYVISTA:
            with self.assertRaises(ImportError) as caught:
                d.show()
            self.assertIn("uv run --group show", str(caught.exception))
            return
        # with PyVista: the surface, two alpha- and two beta-curves, the arrow heads, the
        # basepoints, the labels and the relators in the corner are in the plotter (with
        # the labels as formulas or as plain text), and a picture can be written
        for formulas in (True, False):
            plotter = picture.plotter(off_screen=True, window_size=(400, 300), mesh=0.15, formulas=formulas)
            names = set(plotter.actors)
            self.assertLessEqual({"surface", "alpha a", "alpha b", "beta 1", "beta 2", "basepoint 1", "basepoint 2",
                                  "relator 1", "relator 2"}, names)
            self.assertEqual(len([name for name in names if name.startswith("arrow ")]), len(picture.arrows()))
            self.assertEqual(len([name for name in names if name.startswith("label ")]), 4)
            self.assertIn("b^{-2}a" if formulas else "b^-2 a", plotter.actors["relator 1"].GetInput())
            plotter.close()
        with tempfile.TemporaryDirectory() as tmp:
            d.show(screenshot=os.path.join(tmp, "d.png"), window_size=(400, 300), mesh=0.15)
            self.assertGreater(os.path.getsize(os.path.join(tmp, "d.png")), 1000)

    def test_page(self):
        gens, rels = check.parse_presentation(["BBa", "Ab"])
        d = heegaard.diagram_for_presentation(gens, rels, relax_iterations=120)
        page = d.to_html()
        self.assertIn("pretzel-viewer", page)
        self.assertIn("three.module.js", page)
        self.assertIn("cut open along the", page)
        self.assertIn("2 equal rings", page)              # the surface in space is the bouquet of rings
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


class BouquetTests(unittest.TestCase):
    """The picture in space on a bouquet of equal rings (bouquet.py)."""

    CASES = (["a"], ["aaa"], ["BBa", "Ab"], ["B", "Ab"], ["aBBaBBaB", "BaBaB"], ["BBa", "AbAbb"],
             ["ab", "ab"],                       # two components
             ["abc", "bca", "cab"], ["c", "bb", "abb"],
             ["ab", "c", "c"])                   # three components

    @staticmethod
    def _diagram(rels):
        gens, rels = check.parse_presentation(rels)
        return gens, rels, heegaard.diagram_for_presentation(gens, rels, relax_iterations=20)

    def test_rings(self):
        for g in (1, 2, 3):
            rings = bouquet._rings(g)
            self.assertEqual(len(rings), g)
            for k, ring in enumerate(rings):
                # all rings are equal, and they lie in the plane z = 0 around the middle
                self.assertEqual((ring.rho, ring.r, ring.C[2]), (1.0, bouquet.THICK, 0.0))
                self.assertAlmostEqual(math.hypot(*ring.C), math.hypot(*rings[0].C))
                for phi in (0.0, 1.0, math.pi, 4.0):
                    p = ring.belt(phi)
                    dist, s = ring.distance(p)
                    self.assertAlmostEqual(dist, ring.r)
                    self.assertAlmostEqual(s, ring.length / 2)                  # the belt is half way round
                    self.assertLess(math.dist(p, ring.point(ring.length / 2, -phi - math.pi / 2)), 1e-9)
                # the belt is on the far side: 0 at the hole, pi at the outline
                self.assertAlmostEqual(math.hypot(*ring.belt(0.0)) + 2 * ring.r, math.hypot(*ring.belt(math.pi)))
                self.assertGreater(ring.belt(math.pi / 2)[2], 0.0)
                # neighbours touch: the circles in their middles meet in one point
                if g > 1:
                    self.assertAlmostEqual(math.dist(ring.C, rings[(k + 1) % g].C), 2.0, places=9)
        # the middle is filled: the surface has genus g, not more
        for rels in (["a"], ["B", "Ab"], ["abc", "bca", "cab"]):
            gens, rels, d = self._diagram(rels)
            self.assertEqual(bouquet.Bouquet(d).genus(h=0.15), d.g)

    def test_sheet(self):
        for rels in (["a"], ["B", "Ab"], ["abc", "bca", "cab"]):
            gens, rels, d = self._diagram(rels)
            picture = bouquet.Bouquet(d)
            sheet = picture.sheet
            g = d.g
            # the top sheet, cut open along the belts, is a disk ...
            corners = {v for t in sheet.T for v in t}
            edges = {(min(a, b), max(a, b)) for t in sheet.T for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))}
            self.assertEqual(len(corners) - len(edges) + len(sheet.T), 1)
            self.assertTrue(all(sheet.V[v][2] >= 0.0 for v in corners))
            # ... whose boundary runs along the belts, the rims of the holes and the outline
            self.assertEqual(sorted(sheet.pieces), sorted((name, k) for name in "ABHO" for k in range(g)))
            for k, ring in enumerate(picture.places):
                for part in (0.0, 0.3, 0.5, 1.0):
                    # (up to the size of the triangles: the boundary is a polygon of the mesh)
                    self.assertLess(math.dist(sheet.on_boundary("A", k, part)[1], ring.belt(math.pi * (1 - part))), 0.3 * bouquet.GRID)
                    self.assertLess(math.dist(sheet.on_boundary("B", k, part)[1], ring.belt(math.pi * part)), 0.3 * bouquet.GRID)
                    for name in "HO":
                        self.assertEqual(sheet.on_boundary(name, k, part)[1][2], 0.0)
            angles = [sheet.on_boundary(name, k, part)[0] for k in range(g) for name in "AHBO" for part in (0.0, 0.5, 1.0)]
            self.assertEqual(angles, sorted(angles))
            self.assertAlmostEqual(angles[-1], 2 * math.pi)
            # the map from the round disk is one-to-one: no triangle is turned over
            for a, b, c in sheet.T:
                p, q, r = sheet.flat[a], sheet.flat[b], sheet.flat[c]
                self.assertGreater((q[0] - p[0]) * (r[1] - p[1]) - (r[0] - p[0]) * (q[1] - p[1]), -1e-12)
            for q in ((0.0, 0.0), (0.5, -0.3), (-0.9, 0.2)):
                p = sheet.at(q)
                self.assertGreaterEqual(p[2], 0.0)
                self.assertLess(abs(picture.height(p)), 0.3 * bouquet.GRID)        # a point of the mesh, near the surface
            self.assertIsNone(sheet.at((1.2, 0.0)))                 # not a point of the disk
        # chords that meet the circle at right angles; they end where they should
        chord = bouquet.Sheet.chord(0.3, 2.0)
        centre = (math.cos(1.15) / math.cos(0.85), math.sin(1.15) / math.cos(0.85))
        for q in chord:
            self.assertLess(math.hypot(*q), 1.0)
            self.assertAlmostEqual(math.dist(q, centre), math.tan(0.85))
        self.assertLess(math.dist(chord[0], (math.cos(0.3), math.sin(0.3))), 0.06)
        self.assertLess(math.dist(chord[-1], (math.cos(2.0), math.sin(2.0))), 0.06)
        straight = bouquet.Sheet.chord(0.0, math.pi)
        self.assertTrue(all(abs(q[1]) < 1e-9 for q in straight))

    def test_equator(self):
        for rels in self.CASES:
            with self.subTest(rels=rels):
                gens, rels, d = self._diagram(rels)
                eq = bouquet.Equator(d)
                # every handle once, with its two disks
                self.assertEqual(sorted(i for i, first, second in eq.rings), list(range(d.g)))
                for i, first, second in eq.rings:
                    self.assertEqual({first, second}, {2 * i, 2 * i + 1})
                # a strand passes the belt in one point: the two darts that are glued agree
                for e in d.darts:
                    self.assertAlmostEqual(eq.phi[e], eq.phi[d.B(e)])
                    self.assertTrue(0.0 < eq.phi[e] < 2 * math.pi and abs(eq.phi[e] - math.pi) > 1e-9)
                # an arc changes sheets exactly where it crosses the equator
                crossings = 0
                for index, arc in enumerate(d.arcs):
                    side, stops = eq.stops(index)
                    self.assertEqual(side, eq.port(arc["exit"])[0])
                    changes = len(stops) - 2
                    crossings += changes
                    self.assertEqual(eq.port(arc["entry"])[0] == side, changes % 2 == 0)
                    for piece, k, part in stops[1:-1]:
                        self.assertIn(piece, "HO")
                        self.assertTrue(0.0 < part < 1.0)
                self.assertEqual(crossings, eq.crossings)
                eq.verify()

                # The check notices when the result is spoilt.  Two strands of a handle
                # change places:
                def spoilt():
                    try:
                        eq.verify()
                    except ValueError:
                        return True
                    return False

                wide = [v for v in d.vertices if len(d.vertex_darts[v]) >= 3]
                if wide:
                    e, f = d.vertex_darts[wide[0]][:2]
                    for x, y in ((e, f), (d.B(e), d.B(f))):
                        eq.phi[x], eq.phi[y] = eq.phi[y], eq.phi[x]
                    self.assertTrue(spoilt())
                    for x, y in ((e, f), (d.B(e), d.B(f))):
                        eq.phi[x], eq.phi[y] = eq.phi[y], eq.phi[x]
                # ... an arc starts on the wrong sheet:
                side, passes = eq.arcs[0]
                eq.arcs[0] = ("bottom" if side == "top" else "top", passes)
                self.assertTrue(spoilt())
                eq.arcs[0] = (side, passes)
                # ... two arcs change places where they cross a piece of the equator:
                where = {}
                for index, (side, passes) in enumerate(eq.arcs):
                    for j, (piece, k, part) in enumerate(passes):
                        where.setdefault((piece, k), []).append((index, j))
                for pair in where.values():
                    if len(pair) >= 2:
                        (i1, j1), (i2, j2) = pair[:2]
                        eq.arcs[i1][1][j1], eq.arcs[i2][1][j2] = eq.arcs[i2][1][j2], eq.arcs[i1][1][j1]
                        self.assertTrue(spoilt())
                        eq.arcs[i1][1][j1], eq.arcs[i2][1][j2] = eq.arcs[i2][1][j2], eq.arcs[i1][1][j1]
                        break
                self.assertFalse(spoilt())
        # the equator crosses the curves as seldom as the search finds: a wider search
        # is not worse than a narrow one, and these small diagrams need few crossings
        for rels, most in ((["a"], 0), (["B", "Ab"], 0), (["aaa"], 2), (["BBa", "Ab"], 4), (["CaC", "CCb", "aB"], 6)):
            gens, rels, d = self._diagram(rels)
            self.assertLessEqual(bouquet.Equator(d).crossings, most)
            self.assertLessEqual(bouquet.Equator(d).crossings, bouquet.Equator(d, rims=0).crossings)

    def test_pictures(self):
        for rels in self.CASES:
            with self.subTest(rels=rels):
                gens, rels, d = self._diagram(rels)
                picture = d.pretzel()
                self.assertIsInstance(picture, bouquet.Bouquet)
                self.assertEqual(len(picture.hoops), d.g)
                self.assertEqual([a["generator"] for a in picture.alpha], [g[0] for g in gens])
                eq = picture.equator
                closed = []
                for r, pieces in enumerate(picture.beta):
                    # a closed chain of arcs, one for every letter of the relator
                    self.assertEqual(len(pieces), len(rels[r]))
                    for a, b in zip(pieces, pieces[1:] + pieces[:1]):
                        self.assertEqual(a["kind"], "arc")
                        self.assertLess(math.dist(a["points"][-1], b["points"][0]), 1e-9)
                    closed.append([p for piece in pieces for p in piece["points"][:-1]])
                    # The arc before a letter leads to the belt of its generator and passes
                    # it there, coming from the disk a for the letter a and from the disk
                    # a-bar for the letter A.  (The first disk of a ring is on the side of
                    # its belt where the arc length of the ring is larger.)
                    for j, piece in enumerate(pieces):
                        letter = rels[r][(j + 1) % len(rels[r])]
                        v = d.vertex_of[d.arcs[piece["index"]]["entry"]]
                        self.assertEqual(gens[v // 2][v % 2], letter)
                        ring = picture.hoops[v // 2]
                        following = pieces[(j + 1) % len(pieces)]
                        before = ring.distance(piece["points"][-4])[1] > ring.length / 2
                        after = ring.distance(following["points"][3])[1] > ring.length / 2
                        self.assertEqual((before, after), (True, False) if eq.place[v][1] == "A" else (False, True))
                    # the curve passes the belt of a ring once for every letter of its generator
                    for i in range(d.g):
                        self.assertEqual(picture.passages(r, i), sum(1 for letter in rels[r] if letter in gens[i]))
                # The curves rest on the surface like wires, at the height LIFT, and they
                # are smooth: measured in the tangent plane of the surface, a curve never
                # turns by more than 30 degrees from one point to the next
                for curve in closed:
                    for a, b, c in zip(curve[-1:] + curve[:-1], curve, curve[1:] + curve[:1]):
                        self.assertAlmostEqual(picture.height(b), pretzel.LIFT, delta=0.2 * pretzel.LIFT)
                        self.assertLess(math.dist(b, c), 1.6 * pretzel.SPACING)
                        middle = tuple((x + y) / 2 for x, y in zip(b, c))
                        self.assertGreater(picture.height(middle), 0.7 * pretzel.LIFT)
                        n = pretzel._unit(picture.gradient(b))
                        u, v = pretzel._add(b, a, -1.0), pretzel._add(c, b, -1.0)
                        u = pretzel._unit(pretzel._add(u, n, -pretzel._dot(u, n)))
                        v = pretzel._unit(pretzel._add(v, n, -pretzel._dot(v, n)))
                        self.assertLess(math.degrees(math.acos(max(-1.0, min(1.0, pretzel._dot(u, v))))), 30.0)
                for curve in picture.alpha:
                    for p in curve["points"]:
                        self.assertAlmostEqual(picture.height(p), pretzel.LIFT, delta=0.2 * pretzel.LIFT)
                # The curves do not meet: a point of a curve is further than two radii of
                # the curves from every segment of a curve, except from those near it on
                # its own curve (less than 0.2 along it).  The picture has measured this
                # itself; here it is measured again, without its shortcuts
                self.assertGreater(picture.apart(), 2 * pretzel.TUBE)
                if rels in (["BBa", "Ab"], ["ab", "c", "c"]):
                    least = float("inf")
                    for c, curve in enumerate(closed):
                        length = sum(math.dist(p, q) for p, q in zip(curve, curve[1:] + curve[:1]))
                        next_to = math.ceil(0.2 * len(curve) / length)
                        for i, p in enumerate(curve):
                            for c2, other in enumerate(closed):
                                for j, (a, b) in enumerate(zip(other, other[1:] + other[:1])):
                                    if c2 == c and min((i - j) % len(curve), (j + 1 - i) % len(curve)) <= next_to:
                                        continue
                                    if abs(p[0] - a[0]) > 0.2 or abs(p[1] - a[1]) > 0.2 or abs(p[2] - a[2]) > 0.2:
                                        continue
                                    least = min(least, pretzel._point_segment(p, a, b)[0])
                    self.assertAlmostEqual(least, picture.apart())
                # arrow heads, basepoints and labels, as on the older picture
                arrows = picture.arrows()
                self.assertEqual({r for r, point, direction in arrows}, set(range(len(rels))))
                self.assertEqual([r for r, point in picture.basepoints()], list(range(len(rels))))
                self.assertEqual(len(picture.labels()), d.g + len(rels))
                for letter, subscript, point, colour in picture.labels():
                    self.assertGreater(picture.height(point), 0.05)           # the labels stand outside the surface
                # the web page gets the rings as the surface, without a body
                scene = picture.scene()
                self.assertEqual((scene["body"], scene["flat"], len(scene["hoops"])), (False, 1.0, d.g))
                self.assertTrue(all(h["psi"] == math.pi and h["r"] == h["r_foot"] for h in scene["hoops"]))
                self.assertEqual(len(scene["arrows"]), len(arrows))
                self.assertEqual(picture.genus(h=0.15), d.g)

    @staticmethod
    def _passages_along_belts(picture):
        """For every belt, the gaps between the points where the beta-curves pass it, as
        angles around the tube, in the order around the belt."""
        out = []
        for ring in picture.hoops:
            angles = []
            for pieces in picture.beta:
                points = [p for piece in pieces for p in piece["points"][:-1]]
                for p, q in zip(points, points[1:] + points[:1]):
                    (dp, sp), (dq, sq) = ring.distance(p), ring.distance(q)
                    if max(dp, dq) < 1.5 * ring.r and 0.2 < sp / ring.length < 0.8 and 0.2 < sq / ring.length < 0.8 \
                            and (sp > ring.length / 2) != (sq > ring.length / 2):
                        angles.append(bouquet.Bouquet._belt_angle(ring, p) % (2 * math.pi))
            angles.sort()
            out.append([(b - a) % (2 * math.pi) for a, b in zip(angles, angles[1:] + angles[:1])])
        return out

    @staticmethod
    def _spacing(picture):
        """For every point of the beta-curves, the distance to the nearest point of another
        strand (of another curve, or of its own curve further than 0.6 along it); sorted."""
        curves = [[p for piece in pieces for p in piece["points"][:-1]] for pieces in picture.beta]
        out = []
        for c, curve in enumerate(curves):
            n = len(curve)
            length = sum(math.dist(p, q) for p, q in zip(curve, curve[1:] + curve[:1]))
            own = math.ceil(0.6 * n / length)
            for i, p in enumerate(curve[::3]):
                i *= 3
                out.append(min(math.dist(p, q) for c2, other in enumerate(curves) for j, q in enumerate(other)
                               if c2 != c or min(abs(i - j), n - abs(i - j)) > own))
        return sorted(out)

    def test_curves_spread_out_evenly(self):
        # The curve of a^7 runs seven times around the ring.  Pushed apart, its strands
        # lie evenly around the tube, along the whole ring; without the push they are
        # pulled to the hole, where the ring is shortest
        gens, rels, d = self._diagram(["aaaaaaa"])
        picture = bouquet.Bouquet(d)
        self.assertTrue(picture.spread)
        gaps = self._passages_along_belts(picture)[0]
        self.assertEqual(len(gaps), 7)
        self.assertLess(max(gaps) / min(gaps), 1.3)
        near = self._spacing(picture)
        self.assertGreater(near[0], 0.25)                 # evenly: 2 * 0.4 * sin(pi / 7) = 0.35 apart
        spread, rounds = bouquet.SPREAD, bouquet.AFTER
        bouquet.SPREAD, bouquet.AFTER = 0, pretzel.SMOOTHING
        try:
            unspread = bouquet.Bouquet(d)
        finally:
            bouquet.SPREAD, bouquet.AFTER = spread, rounds
        gaps = self._passages_along_belts(unspread)[0]
        self.assertGreater(max(gaps) / min(gaps), 3.0)
        self.assertLess(self._spacing(unspread)[0], 0.1)
        # Two curves around two rings: the passages lie evenly along each belt, and
        # nowhere are two strands much closer to each other than in most places
        gens, rels, d = self._diagram(["aBBaBBaB", "BaBaB"])
        picture = bouquet.Bouquet(d)
        for gaps in self._passages_along_belts(picture):
            self.assertLess(max(gaps) / min(gaps), 1.6)
        near = self._spacing(picture)
        self.assertGreater(near[0], 0.2)
        self.assertGreater(near[len(near) // 20], 0.75 * near[len(near) // 2])
        # the curves were pushed in this many rounds (fewer if they came to rest)
        self.assertLessEqual(picture.rounds, bouquet.SPREAD)

    def test_the_curves_are_only_smoothed_if_the_push_goes_wrong(self):
        gens, rels, d = self._diagram(["BBa", "Ab"])
        spread = bouquet.Bouquet._spread

        def wrong(self, curves, marks, pins, rounds=None):
            # pull a curve over a belt: it then passes the belt twice more
            spread(self, curves, marks, pins, rounds)
            ring = pins[0][0]
            k = marks[0][1] - 2
            curves[0][k] = self.project(ring.belt(1.5))

        bouquet.Bouquet._spread = wrong
        try:
            picture = bouquet.Bouquet(d)
        finally:
            bouquet.Bouquet._spread = spread
        self.assertFalse(picture.spread)
        for r in range(len(rels)):
            for i in range(d.g):
                self.assertEqual(picture.passages(r, i), sum(1 for letter in rels[r] if letter in gens[i]))

    def test_the_older_picture_stands_in(self):
        gens, rels, d = self._diagram(["BBa", "Ab"])
        verify = bouquet.Equator.verify

        def fails(self):
            raise ValueError("spoilt for the test")

        bouquet.Equator.verify = fails
        try:
            with self.assertRaises(ValueError):
                bouquet.Bouquet(d)
            picture = d.pretzel()
        finally:
            bouquet.Equator.verify = verify
        # no picture is drawn on the rings that has not passed the check ...
        self.assertNotIsInstance(picture, bouquet.Bouquet)
        self.assertIsInstance(picture, pretzel.Pretzel)
        self.assertIn("a round body with 2 handles", d.to_html())
        # ... or whose curves meet: that is measured for every picture
        gens, rels, d = self._diagram(["BBa", "Ab"])
        picture = bouquet.Bouquet(d)
        self.assertGreater(picture.apart(), 2 * pretzel.TUBE)
        picture.beta[1][0]["points"][2] = picture.beta[0][0]["points"][2]
        self.assertEqual(picture.apart(), 0.0)
        # ... and the rings are for genus 1, 2 and 3
        gens, rels, d = self._diagram(["d", "bA", "C", "dc"])
        with self.assertRaises(ValueError):
            bouquet.Bouquet(d)


if __name__ == "__main__":
    unittest.main()
