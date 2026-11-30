#!/usr/bin/env python3
"""Check whether the presentation complex of a balanced group presentation is the spine
of a closed orientable 3-manifold (Neuwirth's algorithm), and optionally draw the
corresponding Heegaard diagram.

    uv run check.py BBa Ab              # <a, b | b^-2 a, a^-1 b>
    uv run check.py BBa Ab --heegaard   # ... and open the Heegaard diagram in the browser
    uv run --group show check.py BBa Ab --show    # ... or in a window of its own (PyVista)

Relators are words in the generators; a capital letter is the inverse of the lowercase
generator (A = a^-1).  The generators are the letters that occur, in alphabetical order;
a balanced presentation needs as many relators as generators.

Exit status: 0 if the presentation complex is a spine, 1 if it is not, 2 for bad input.
"""

import argparse
import importlib.util
import os
import sys
import time
import webbrowser

import neuwirth as nw
import neuwirthcheck


def parse_presentation(words, generators=None):
    """Turn the relator words into the (gen, rel) input of neuwirthcheck."""
    if not words:
        raise ValueError("no relators given")
    for w in words:
        if not w.isalpha() or not w.isascii():
            raise ValueError("relator %r: only the letters a-z and A-Z are allowed" % w)
    letters = sorted({c.lower() for w in words for c in w})
    if generators is None:
        gens = letters
    else:
        gens = list(generators.lower())
        if not generators.isalpha() or not generators.isascii() or len(set(gens)) != len(gens):
            raise ValueError("--generators needs distinct letters, e.g. 'abc'")
        missing = [c for c in letters if c not in gens]
        if missing:
            raise ValueError("the relators use the generator(s) %s, which are not in --generators %r"
                             % (", ".join(missing), generators))
    if len(words) != len(gens):
        raise ValueError("a balanced presentation needs as many relators as generators: "
                         "got %d relator(s) for the generators %s" % (len(words), ", ".join(gens)))
    unused = [g for g in gens if g not in letters]
    if unused:
        raise ValueError("the generator(s) %s do not occur in any relator; Neuwirth's algorithm needs "
                         "every generator to occur" % ", ".join(unused))
    return [[g, g.upper()] for g in gens], list(words)


def presentation_text(gens, rels):
    def word(w):
        out = []
        k = 0
        while k < len(w):
            letter = w[k]
            j = k
            while j < len(w) and w[j] == letter:
                j += 1
            count = j - k
            exponent = count if letter.islower() else -count
            out.append(letter.lower() if exponent == 1 else "%s^%d" % (letter.lower(), exponent))
            k = j
        return " ".join(out)
    return "<%s | %s>" % (", ".join(g[0] for g in gens), ", ".join(word(w) for w in rels))


def output_name(rels, extension):
    return "heegaard-%s.%s" % ("-".join(rels), extension)


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="check.py",
        description="Decide with Neuwirth's algorithm whether the presentation complex of a balanced "
                    "group presentation is the spine of a closed orientable 3-manifold.",
        epilog="Example: `uv run check.py BBa Ab` checks <a, b | b^-2 a, a^-1 b>.  Exit status 0 means "
               "spine, 1 means not a spine, 2 means bad input.",
    )
    parser.add_argument("relators", nargs="+", metavar="RELATOR",
                        help="relator words; capital letters are inverses (A = a^-1)")
    parser.add_argument("-g", "--generators", metavar="LETTERS",
                        help="the generators, e.g. 'abc' (default: the letters that occur)")
    parser.add_argument("--heegaard", action="store_true",
                        help="draw the Heegaard diagram of the spine found on the genus-g surface and open "
                             "it in the browser (written to heegaard-<relators>.html in the current directory; "
                             "for genus at most 3 the surface is shown in space and can be turned around, "
                             "which needs three.js from a CDN)")
    parser.add_argument("--svg", metavar="FILE", help="also write the Heegaard diagram as SVG")
    parser.add_argument("--tikz", metavar="FILE", help="also write the Heegaard diagram as a TikZ picture")
    parser.add_argument("--html", metavar="FILE", help="write the Heegaard diagram page to this file")
    parser.add_argument("--planar", action="store_true",
                        help="with --svg/--tikz: the planar diagram (surface cut open along the alpha-curves) "
                             "instead of the drawing on the surface")
    parser.add_argument("--no-open", action="store_true", help="with --heegaard: do not open the browser")
    parser.add_argument("--show", action="store_true",
                        help="show the Heegaard diagram on the surface in space in a window of its own, which "
                             "can be turned with the mouse; no browser and no file (genus at most 3; needs "
                             "PyVista: `uv run --group show check.py ... --show`)")
    parser.add_argument("--png", metavar="FILE",
                        help="write the picture of the diagram on the surface in space as a PNG image (genus at "
                             "most 3; needs PyVista, like --show)")
    parser.add_argument("--exhaustive", action="store_true",
                        help="when the link graph has L > 1 components, decide Neuwirth's condition (i) by trying "
                             "every placement of the components (every permutation F) instead of comparing the "
                             "numbers of orbits of <AC, BC> and <A, C>; the verdict is the same, this is slower")
    parser.add_argument("-q", "--quiet", action="store_true", help="print only the verdict")
    args = parser.parse_args(argv)

    try:
        gens, rels = parse_presentation(args.relators, args.generators)
    except ValueError as exc:
        parser.error(str(exc))
    if (args.show or args.png) and importlib.util.find_spec("pyvista") is None:
        # said before the search, which can take long
        parser.error("%s needs PyVista, which is not installed; with uv: `uv run --group show check.py ...`, "
                     "otherwise `pip install pyvista`" % ("--show" if args.show else "--png"))

    print("Presentation %s" % presentation_text(gens, rels))
    A, B, C = neuwirthcheck.neuwirth_data(gens, rels)
    prev = nw.prevalences(gens, rels)
    configurations = 1
    for p in prev:
        for j in range(1, p):
            configurations *= j
    if not args.quiet:
        print("Sheets per generator: %s; configurations to try: %d" % (
            ", ".join("%s: %d" % (g[0], p) for g, p in zip(gens, prev)), configurations))
        sys.stdout.flush()

    t0 = time.time()
    found = neuwirthcheck.find_2_spine(A, B, C, exhaustive=args.exhaustive)
    elapsed = time.time() - t0

    if found is None:
        several = neuwirthcheck.count_orbits(A, C) > 1
        print("K_P is NOT the spine of a closed orientable 3-manifold (no configuration works%s; %.1fs)"
              % (", whatever the placement F of the components" if several else "", elapsed))
        if args.heegaard or args.svg or args.tikz or args.html or args.show or args.png:
            print("No Heegaard diagram to draw.")
        return 1

    p, Ap, F = found
    L = neuwirthcheck.count_orbits(Ap, C)
    print("K_P IS the spine of a closed orientable 3-manifold (%.1fs)" % elapsed)
    if not args.quiet:
        identity = list(p) == list(range(1, 2 * sum(prev) + 1))
        print("Witnessing configuration:")
        print("  reordering p = %s" % ("identity" if identity else p.cycle_string()))
        print("  A = %s" % Ap.cycle_string())
        print("  B = %s" % B.cycle_string())
        print("  C = %s" % C.cycle_string(singletons=True))
        print("  L = |<A, C>| = %d%s" % (L, "" if L == 1 else "  (the link graph has %d components)" % L))
        if L > 1:
            AC, BC = Ap.right_action_product(C), B.right_action_product(C)
            print("  F = %s  (places the components on the sphere: it joins the faces of these points)"
                  % F.cycle_string())
            print("  |<AC, BC>| = %d and |<AC, BC, F>| = %d" % (
                neuwirthcheck.count_orbits(AC, BC), neuwirthcheck.count_orbits_3(AC, BC, F)))
            if args.exhaustive:
                placements = list(neuwirthcheck.all_F(Ap, C))
                good = sum(1 for G in placements if neuwirthcheck.count_orbits_3(AC, BC, G) == 1)
                print("  %d of the %d placements of the components satisfy condition (i) for this A"
                      % (good, len(placements)))

    if args.heegaard or args.svg or args.tikz or args.html or args.show or args.png:
        import heegaard
        t0 = time.time()
        diagram = heegaard.HeegaardDiagram(gens, rels, p, Ap, B, C, F=F)
        # the regions of the sphere: every join of the placement F makes one region out of two faces
        regions = len(diagram.faces) - (diagram.L - 1)
        if not args.quiet:
            warning = ""
            if diagram.crossings():
                warning = "; WARNING: the drawing has crossings"
            elif not diagram.rotations_ok() or diagram.drawn_regions() != diagram.regions:
                warning = "; WARNING: the drawing does not show the diagram correctly"
            print("Heegaard diagram laid out in %.1fs (%d arc%s, %d region%s%s)" % (
                time.time() - t0, len(diagram.arcs), "" if len(diagram.arcs) == 1 else "s",
                regions, "" if regions == 1 else "s", warning))
        written = []
        if args.planar:
            renderer = diagram
        else:
            from surface import SurfaceDrawing
            renderer = SurfaceDrawing(diagram)
        if args.svg:
            with open(args.svg, "w", encoding="utf-8") as fh:
                fh.write(renderer.to_svg())
            written.append(args.svg)
        if args.tikz:
            with open(args.tikz, "w", encoding="utf-8") as fh:
                fh.write(renderer.to_tikz())
            written.append(args.tikz)
        html_path = args.html
        if args.heegaard and html_path is None:
            html_path = output_name(rels, "html")
        if html_path:
            with open(html_path, "w", encoding="utf-8") as fh:
                fh.write(diagram.to_html())
            written.append(html_path)
            if not args.quiet and diagram.pretzel() is not None:
                print("The page shows the surface in space (three.js from cdn.jsdelivr.net; drag to turn it).")
        if args.png:
            if diagram.pretzel() is None:
                print("No picture in space for this diagram (it needs genus at most 3): %s not written." % args.png)
            else:
                diagram.show(screenshot=args.png)
                written.append(args.png)
        for path in written:
            print("Wrote %s" % path)
        if args.heegaard and not args.no_open:
            url = "file://" + os.path.abspath(html_path)
            if not webbrowser.open(url):
                print("Could not open a browser; open %s yourself." % html_path)
        if args.show:
            if diagram.pretzel() is None:
                print("No picture in space for this diagram (it needs genus at most 3): nothing to show.")
            else:
                if not args.quiet:
                    print("Showing the diagram in a window (drag to turn it; close the window to go on).")
                    sys.stdout.flush()
                diagram.show()
    return 0


if __name__ == "__main__":
    sys.exit(main())
