# Neuwirth's algorithm

Given a balanced group presentation $P$ (as many relators as generators), this program decides with Neuwirth's algorithm whether the presentation complex $K_P$ is a spine of a closed orientable 3-manifold. If it is, the program draws the Heegaard diagram that the algorithm finds.

L. Neuwirth, *An algorithm for the construction of 3-manifolds from 2-complexes*, Proc. Cambridge Philos. Soc. 64 (1968), 603–613.

![The Heegaard diagram of ⟨a, b | ab⁻²ab⁻²ab⁻¹, b⁻¹ab⁻¹ab⁻¹⟩ on the genus-2 surface](docs/heegaard-genus-2.png)

*The Heegaard diagram of $\langle a, b \mid ab^{-2}ab^{-2}ab^{-1},\ b^{-1}ab^{-1}ab^{-1}\rangle$: the belt circles $\alpha_a$, $\alpha_b$ and one $\beta$-curve per relator, read in the direction of the arrows.*

## Requirements

You need Python 3.9 or newer and nothing else. The project is managed with [uv](https://docs.astral.sh/uv/): `uv run` creates the virtual environment on first use. Only the window of `--show` and the image of `--png` need more, namely [PyVista](https://pyvista.org). uv installs it when it is asked for with `--group show`.

## Usage

### Command line

Write the relators as words in the generators, where a capital letter is the inverse of the lowercase generator (`A` = $a^{-1}$). The generators are the letters that occur, in alphabetical order. For $\langle a, b \mid b^{-2}a,\ a^{-1}b\rangle$ run

    uv run check.py BBa Ab

This prints the verdict together with the witness: the permutations $A$, $B$, $C$ and the cyclic order of the sheets that makes $K_P$ a spine, and the permutation $F$ when the link graph is disconnected (see below).

- **Exit status:** 0 if $K_P$ is a spine, 1 if it is not, and 2 for bad input.
- **Generators:** `-g abc` fixes the generators explicitly.
- **Quiet:** `-q` prints only the verdict.
- **All options:** `uv run check.py --help`.

A presentation that is not balanced is rejected, and so is a generator that occurs in no relator, because Neuwirth's algorithm needs every generator to occur.

### Heegaard diagrams

    uv run check.py BBa Ab --heegaard

draws the Heegaard diagram on a web page (`heegaard-BBa-Ab.html` in the current directory) and opens it in the browser.

- `--no-open` writes the page without opening it.
- `--html FILE` writes the page to the given file.
- `--svg FILE` and `--tikz FILE` write the diagram as an SVG image or as a TikZ picture. The TikZ picture needs `\usetikzlibrary{arrows.meta, decorations.markings}`.
- `--planar` makes `--svg` and `--tikz` write the diagram cut open along the $\alpha$-curves (see below).

To see the surface in space in a window of its own instead (genus at most 3; drag to turn the surface):

    uv run --group show check.py BBa Ab --show

This needs no browser and writes no file. The relator of every $\beta$-curve is shown in a corner of the window. `--png FILE` writes the same picture as an image.

### From Python

    import check, heegaard, surface
    from neuwirthcheck import neuwirth_data, find_2_spine

    gens, rels = check.parse_presentation(["BBa", "Ab"])
    A, B, C = neuwirth_data(gens, rels)
    find_2_spine(A, B, C)          # the witness (reordering of the sheets, A', F), or None
    d = heegaard.diagram_for_presentation(gens, rels)    # None if K_P is not a spine
    d.show()                       # the window; d.show(screenshot="d.png") writes the picture
    d                              # in a Jupyter notebook: the diagram cut open along the alpha-curves
    surface.SurfaceDrawing(d)      # ... and drawn on a ball with handles
    d.pretzel().plotter()          # the PyVista plotter, for anything else

`neuwirthcheck.check_presentation([['a','A'],['b','B']], ['BBa', 'Ab'])` prints the verdict and returns it as a boolean. This is the function behind the command line.

## The pictures

**The surface in space (genus at most 3).** The web page and the window show the genus-$g$ surface as $g$ equal rings that lie in one plane and meet in the middle, blended into one smooth surface. Every ring is the handle of a generator. The $\alpha$-curves are the belt circles of the rings: $\alpha_a$ goes round the far side of the ring of $a$.

The coloured curves are the $\beta$-curves, one per relator, read in the direction of the arrows. Every letter of a relator is a passage along the handle of that generator, crossing its belt circle once. The dot marks the basepoint, on the arc between the last and the first letter. The direction of a curve plays no role in whether $K_P$ is a spine; it only says how the relator is read. Cutting the surface along the $\beta$-curves leaves it connected, which is exactly what Neuwirth's algorithm checks.

The web page uses [three.js](https://threejs.org), loaded from cdn.jsdelivr.net, so it needs the network. Without it, the page shows the drawing on a ball with handles instead.

<p>
<img src="docs/heegaard-planar.svg" width="49%" alt="The same diagram cut open along the alpha-curves">
<img src="docs/heegaard-ball.svg" width="49%" alt="The same diagram on a ball with handles">
</p>

**The diagram cut open along the $\alpha$-curves** (left). This is a sphere with $2g$ disks removed. The disks $a$ and $\bar a$ are the two feet of the handle of $a$. Their boundary circles are identified so that the points with the same number coincide. These points are the sheets of the generator, the points of the set $E$ on which $A$, $B$ and $C$ act. Entering the disk $a$ and leaving from $\bar a$ reads the letter $a$. Every page shows this view below the surface.

**A ball with handles** (right). For genus 4 and more, in the SVG and TikZ output, and whenever no picture in space can be made, the surface is drawn as a ball with $g$ handles. The belt circles go around the middles of the tubes, and hidden parts are dashed. A strand over a handle may wind around the tube, because the diagram forces the positions at which the curve arrives at the two ends of the handle.

A diagram is drawn only when there is one. If $K_P$ is not a spine, `check.py` says so and writes no file, and `HeegaardDiagram` raises `ValueError` for a configuration that fails condition (i) or (ii) of Neuwirth's theorem.

### How the pictures are made

**The planar diagram** is computed from the combinatorial data alone. A Tutte embedding of the map is followed by a force-directed relaxation that never changes the combinatorial embedding, so the picture is always a correct diagram. For the presentations of the paper this takes a few seconds.

When the link graph has $L > 1$ components, the arcs and disks on the sphere form $L$ connected pieces. They are placed as the permutation $F$ says: the faces that $F$ joins become one region of the picture.

- Every piece is laid out on its own, with a prescribed unbounded face.
- The pieces that touch the outer region are put next to each other.
- A piece that lies inside a face of another piece is drawn first. That face holds a round placeholder of its size while the piece around it is laid out.

`HeegaardDiagram.drawn_regions()` reads the regions back from the finished drawing, and `check.py` warns if they are not the ones that $F$ prescribes. For $\langle a, b \mid ab, ab\rangle$, a diagram of $S^1 \times S^2$, run `uv run check.py ab ab --heegaard`.

**The picture in space** (`bouquet.py`) does not use the planar drawing, only the diagram itself. The plane through the rings cuts the surface into a top and a bottom sheet along $g + 1$ circles: the rims of the holes and the outline. Call these circles the equator. Each sheet, cut open along the belt circles, is a disk. The construction has four steps:

1. **The equator in the diagram.** In the diagram cut open along the $\alpha$-curves, the equator is one closed curve through all $2g$ disks. It comes along the outline to a disk, runs around the hole to the other disk of the same handle, and goes on along the outline to the next handle. `Equator` looks for such a curve that crosses few arcs of the diagram.
2. **The chords.** On each sheet the pieces of the $\beta$-curves are chords of a disk that do not cross. So only the order of their ends matters. They are drawn as circular arcs that meet the boundary of a round disk at right angles. A harmonic map of a triangle mesh of the sheet carries them from the round disk onto the surface (`Sheet`).
3. **The check.** Before anything is drawn, `Equator.verify` checks that the two sheets with their chords are the given diagram:
   - the chords do not cross;
   - the strands lie around every belt circle in their cyclic order;
   - the regions of the sheets are the regions of the diagram.

   So the surface with its curves, cut open along the belt circles, is the planar diagram up to a homeomorphism of the sphere that maps every disk to itself. Its curves need not look like those of the planar drawing.
4. **The spacing.** The curves are then spread out evenly. They are treated as if they carried an electric charge: every point is pushed away from the points of the other curves by a force that falls off as the inverse square of the distance, while every curve is pulled taut like a rubber band.
   - The points where a curve passes a belt circle slide along it, so the passages spread out evenly too.
   - A point never moves further than 0.4 of its distance from the nearest other curve, so curves cannot pass through each other.
   - A short round of curve shortening then smooths the curves.
   - The curves rest on the surface like wires, slightly outside it, so that no part of them is hidden.

After this it is checked that every curve passes each belt circle once for every letter of that generator, and that no two curves are closer than two radii (curves that cross would be). If the spacing fails these checks, the curves are only smoothed. If no equator is found or a check fails, an older picture is drawn: a round body with handles that stand where the planar drawing has its disks (`pretzel.Pretzel`).

## Disconnected link graph ($L > 1$)

Let $L = |A, C|$ be the number of orbits of the group generated by $A$ and $C$. This is the number of connected components of the link graph of the vertex of $K_P$ (the Whitehead graph of the relators), and it does not depend on the admissible $A$.

Neuwirth's condition (ii), $|A| - |C| + 2L = |AC|$, says that every component, with the cyclic orders of the sheets given by $C$, is drawn on a 2-sphere. For $L > 1$ this leaves open how the components lie on the one sphere around the vertex: which face of one component contains another component. This is what the additional permutation $F$ of Neuwirth's theorems for $L > 1$ records.

- $F$ is a product of $L - 1$ transpositions $(y, x)$ that join the $L$ orbits of $\langle A, C\rangle$ to a tree.
- The transposition $(y, x)$ joins the face of $y$ to the face of $x$; the face of a point is its cycle of $AC$.
- Condition (i) asks that $\langle AC, BC, F\rangle$ be transitive. Only the faces that are joined matter for (i).

A choice of faces to be joined is called a *placement* of the components here. Components with $f_1, \dots, f_L$ faces have $f_1 \cdots f_L\,(f_1 + \dots + f_L - L + 1)^{L-2}$ placements.

This is the $F$ of Neuwirth's paper (section 5). For a spine of a manifold, Theorem 1' takes one cycle of $F$ for every region of the sphere, through one point of each face on its boundary. For a presentation, Theorem 2' works as follows:

- It orders the orbits $O_1, \dots, O_L$ of $\langle A, C\rangle$.
- It selects a point of $O_1$ and one of $O_2$, then one of $O_1 \cup O_2$ and one of $O_3$, and so on. The points are representatives of the orbits of $AC$.
- $F$ permutes cyclically the orbits of the group generated by these transpositions.

The ordering of the orbits and the selection of the pairs are part of the choice: section 3 of the paper applies the theorems "to all possible cyclic orderings (and orbit orderings and pair selections)".

The paper prints $CB$ instead of $BC$ in condition (i) of Theorems 1 and 2', and $BC$ in Theorems 2 and 1', in the proofs and in its example. The two are not interchangeable. $BC$, which is used here, is the one that matches the geometry.

Different placements can give different answers, so it is not enough to try one $F$ for every $A$. Versions up to 0.2 of this code did that, and could wrongly answer "not a spine". For $\langle a, b \mid a^{-1}b^{-1}, a^{-1}b^{-1}\rangle$ there is a single configuration. Two of its four placements satisfy (i) and the other two do not:

    uv run check.py AB AB --exhaustive

This complex is a 2-sphere with two points identified, and hence a spine of $S^1 \times S^2$.

All $F$ are taken into account by the following criterion: for a given $A$, some $F$ satisfies (i) if and only if $|AC, BC| \le |A, C|$.

- **Necessity.** The $L - 1$ transpositions of $F$ cannot join more than $L$ orbits of $\langle AC, BC\rangle$ to one.
- **Sufficiency.** If there are at most $L$ of these orbits, an $F$ can be written down. Call two orbits joined if the transpositions chosen so far connect them. As long as the orbits of $\langle AC, BC\rangle$ are not all joined, there are points $x$ and $y$ that lie in two orbits of $\langle A, C\rangle$ that are not joined and in two orbits of $\langle AC, BC\rangle$ that are not joined; otherwise all orbits of $\langle AC, BC\rangle$ would be joined. Take $(y, x)$ as the next transposition.
- **Under (ii).** If (ii) holds, then $|AC, BC| \ge |A, C|$: cut along the $\beta$-curves and capped off, the $L$ spheres with their handles become $|AC, BC|$ closed surfaces of total Euler characteristic $2L$. So the criterion is then $|AC, BC| = |A, C|$. For $L = 1$ it is Neuwirth's condition (i) without $F$.

In short, $K_P$ is a spine if and only if some admissible $A$ satisfies $|A| - |C| + 2\,|A, C| = |AC|$ and $|AC, BC| = |A, C|$.

The $F$ constructed in this way belongs to the witnessing configuration that `check.py` prints and `find_2_spine` returns. The program checks conditions (i) and (ii) on it as they stand.

- **`--exhaustive`.** In Python, `find_2_spine(A, B, C, exhaustive=True)`. Condition (i) is decided by trying every placement instead. The verdict is the same, and `check.py` also reports how many placements of the configuration satisfy (i).
- **Listing placements.** `placements(A, C)` and `all_F(A, C)` in `neuwirthcheck.py` list the placements and one $F$ for each.
- **Trivial group.** When $P$ presents the trivial group, or more generally when $H_2(K_P; \mathbb{Z}/2) = 0$, the boundary of every orientable thickening is connected. Then every placement satisfies (i) as soon as (ii) holds.

Among the $F$ that satisfy (i), the search returns one that joins faces with many corners, which makes the better picture. `HeegaardDiagram(..., F=...)` draws any other placement that gives a Heegaard diagram.

## Running time

Let $n_i$ be the number of occurrences of the $i$-th generator in the relators and $\ell = n_1 + \dots + n_g$ the total length of the relators, so that $E$ has $2\ell$ points.

- **The search** goes through the $N = (n_1 - 1)! \cdots (n_g - 1)!$ cyclic orders of the sheets around the 1-cells and stops at the first one that works. When $K_P$ is not a spine, it looks at all of them.
- **One configuration** costs $O(\ell \log \ell)$: a fixed number of products, cycle counts and orbit counts of permutations of $2\ell$ points. This is about 30 microseconds for relators of total length 15, the same for $L = 1$ and for $L > 1$.
- **$L > 1$** adds one step for the configuration that is returned: the construction of $F$, in $O(L\,(f^2 + \ell))$ steps, where $f = \ell - 2g + 2L$ is the number of faces.

So the search takes $O(N\,\ell \log \ell)$ steps whatever $L$ is. The factorial $N$ is the number of cyclic orders in Neuwirth's algorithm itself.

With `--exhaustive`, every configuration that satisfies (ii) is tested against all its placements, of which there are $f_1 \cdots f_L\,(f_1 + \dots + f_L - L + 1)^{L-2} \le f^{2L-2}$, each in $O(\ell \log \ell)$ steps. The memory needed is that of the lists of the $(n_i - 1)!$ orders of the sheets of each generator.

A picture in space takes about a second.

## Tests

    uv run python -m unittest

runs the tests in about two minutes. `NEUWIRTH_SLOW_TESTS=1` adds the presentations whose search space has millions of configurations, about five minutes more.

- **`test_permutation.py`** checks `permutation.py` against the documented SageMath behaviour, and the verdicts of Table 1 of the CG:YRF abstract against those of the original SageMath version.
- **`test_neuwirth.py`** checks the case $L > 1$:
  - the criterion above against the search through all placements, on every configuration of a few thousand small presentations;
  - the list of placements;
  - examples with known answers, and the second table of the longer write-up;
  - the numbers of orbits, recomputed from the relators without permutations.
- **`test_check.py`** checks the command line and the Heegaard diagrams:
  - planarity, the rotation system and the Euler characteristic;
  - that the components lie in the picture as $F$ places them, and that nothing is drawn when there is no Heegaard diagram;
  - the equator of the picture in space, and that its check notices a result that was spoilt;
  - the curves in space: they lie outside the surface, are smooth, keep apart, are evenly spaced and pass the belt circles as the relators say;
  - that the arrow heads point the way the relators are read, and the genus of the surface.

`uv run --group show python -m unittest` also makes the picture in the PyVista plotter and writes it to a file. Without the group, these tests check that the missing PyVista is reported.

## The CG:YRF 2026 abstract

The first version of this code was used for the extended abstract *Andrews–Curtis moves do not preserve spinality* (J. Skarby, U. Bauer, M. Tancer, CG:YRF 2026). It shows, on a trivialisation sequence of Miasnikov, that spinality is not invariant under Andrews–Curtis moves. [docs/yrf-2026.md](docs/yrf-2026.md) lists the presentations that were checked, with the verdicts of the abstract and of the current code, which agree. `uv run neuwirthcheck.py` checks them again.

## Licence

MIT; see [LICENSE](LICENSE).
