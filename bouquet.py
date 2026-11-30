"""Heegaard diagrams on a pretzel: a bouquet of g equal rings.

The surface is the same for every diagram of genus g (g = 1, 2, 3): g equal rings
(tori) in one plane around a common middle, blended into one smooth surface, so that all
its holes have the same size.  Every ring is the handle of a generator, and the
alpha-curves are the belt circles of the rings at their far sides.

The plane through the middles of the rings cuts this surface into a top and a bottom
sheet along g + 1 circles, the *equator*: the rim of every hole and the outline.  Each
of the two sheets, cut open along the belts, is a disk.  So a diagram can be drawn on
the surface as soon as an equator is found in it: g + 1 disjoint closed curves, one
that passes once over every handle (the outline) and, for every handle, one that passes
once over this handle and over no other (the rim of its hole).  ``Equator`` looks for
one that crosses the beta-curves seldom, in the diagram cut open along the
alpha-curves, where the equator is one closed curve through all the 2g disks.

On each side of the equator the pieces of the beta-curves are then chords of a disk that
do not cross.  What they look like in the planar drawing plays no role: the chords are
drawn anew, as circles that meet the boundary of a round disk at right angles (which do
not cross either), and carried over to the sheet by a one-to-one map from the round disk
onto the sheet (``Sheet``, a harmonic map of a triangle mesh of the sheet).  ``Bouquet``
puts the pieces together to closed curves and smooths them on the surface, as
``pretzel.Pretzel`` does, from which it has the web page and the window as well.

The diagram that comes out is the given one: cut open along the belts, the surface with
its curves is the planar diagram, up to a homeomorphism of the sphere that maps every
disk to itself (and so comes from a homeomorphism of the surface that maps every
alpha-curve to itself and the beta-curves to the beta-curves).  This is not left to the
construction: ``Equator.verify`` checks it for every equator, from the result alone.
"""

import math
from collections import deque

import pretzel
from pretzel import _add, _cross, _dot, _scale, _unit


# --------------------------------------------------------------------------- maps

class _Map:
    """A map on a sphere (or several), stored by its half-edges.  Every half-edge has its
    face on the left; ``nxt`` leads around the face, ``twin`` to the other side."""

    def __init__(self):
        self.twin, self.nxt, self.prv, self.org = {}, {}, {}, {}
        self.kind, self.tag, self.cont = {}, {}, {}
        self.count = 0

    def copy(self):
        other = _Map()
        for name in ("twin", "nxt", "prv", "org", "kind", "tag", "cont"):
            setattr(other, name, dict(getattr(self, name)))
        other.count = self.count
        return other

    def half_edge(self, org, kind, tag=None):
        h = self.count
        self.count += 1
        self.org[h], self.kind[h], self.tag[h] = org, kind, tag
        return h

    def pair(self, a, b):
        self.twin[a], self.twin[b] = b, a

    def link(self, a, b):
        self.nxt[a], self.prv[b] = b, a

    def head(self, h):
        return self.org[self.twin[h]]

    def faces(self):
        """(the faces as lists of half-edges, half-edge -> number of its face)."""
        faces, face_of = [], {}
        for h in self.nxt:
            if h in face_of:
                continue
            cycle, x = [], h
            while x not in face_of:
                face_of[x] = len(faces)
                cycle.append(x)
                x = self.nxt[x]
            faces.append(cycle)
        return faces, face_of

    def subdivide(self, h, vertex):
        """Put a vertex on the edge of h.  h keeps its beginning and now ends at the
        vertex; returns the half-edge that goes on from there."""
        t = self.twin[h]
        h2 = self.half_edge(vertex, self.kind[h], self.tag[h])
        t2 = self.half_edge(vertex, self.kind[t], self.tag[t])
        self.link(h2, self.nxt[h])
        self.link(h, h2)
        self.link(t2, self.nxt[t])
        self.link(t, t2)
        self.pair(h, t2)
        self.pair(t, h2)
        if h in self.cont:
            self.cont[h2] = self.cont[h]
        if t in self.cont:
            self.cont[t2] = self.cont[t]
        self.cont[h], self.cont[t] = h2, t2
        return h2

    def add_edge(self, x, y, kind, tag=None):
        """A new edge through the face of x and y, from the end of x to the end of y.
        (It cuts the face in two; if x and y lie in two faces, it joins them.)  Returns
        the half-edge from the end of x to the end of y."""
        a = self.half_edge(self.head(x), kind, tag)
        b = self.half_edge(self.head(y), kind, tag)
        self.pair(a, b)
        after_x, after_y = self.nxt[x], self.nxt[y]
        self.link(x, a)
        self.link(a, after_y)
        self.link(y, b)
        self.link(b, after_x)
        return a

    def route(self, start, goal):
        """The way from the face of the half-edge ``start`` to the face of ``goal`` that
        crosses as few arcs as possible, without entering a disk or crossing the equator
        as far as it is drawn: (number of arcs crossed, the half-edges crossed)."""
        faces, face_of = self.faces()
        source, target = face_of[start], face_of[goal]
        cost, back = {source: 0}, {}
        queue = deque([source])
        while queue:
            f = queue.popleft()
            if f == target:
                break
            for h in faces[f]:
                if self.kind[h] not in ("arc", "bridge"):
                    continue
                step = 1 if self.kind[h] == "arc" else 0
                other = face_of[self.twin[h]]
                if other not in cost or cost[f] + step < cost[other]:
                    cost[other] = cost[f] + step
                    back[other] = (f, h)
                    if step:
                        queue.append(other)
                    else:
                        queue.appendleft(other)
        if target not in cost:
            return None
        crossed, f = [], target
        while f != source:
            f, h = back[f]
            crossed.append(h)
        return cost[target], crossed[::-1]

    def distances(self, start):
        """Number of arcs to cross from the face of ``start`` to every face: (face of a
        half-edge, face -> number)."""
        faces, face_of = self.faces()
        source = face_of[start]
        cost = {source: 0}
        queue = deque([source])
        while queue:
            f = queue.popleft()
            for h in faces[f]:
                if self.kind[h] not in ("arc", "bridge"):
                    continue
                step = 1 if self.kind[h] == "arc" else 0
                other = face_of[self.twin[h]]
                if other not in cost or cost[f] + step < cost[other]:
                    cost[other] = cost[f] + step
                    if step:
                        queue.append(other)
                    else:
                        queue.appendleft(other)
        return face_of, cost


class Equator:
    """An equator of a Heegaard diagram (see the description of the module), and the
    diagram as it lies on the two sides of it.

    ``rings``: the handles in the order in which the equator meets them, counter-clockwise
    seen from above, as (generator, first disk, second disk): the equator comes along the
    outline to the first disk, runs around the hole to the second disk and goes on along
    the outline.  ``phi``: for every dart, where its strand passes the belt of its ring,
    as an angle around the tube: 0 at the hole, pi at the outline, between them on top.
    ``arcs``: for every arc of the diagram, from its exit to its entry, the side on which
    it starts ("top" or "bottom") and the places where it crosses the equator and changes
    sides, each as (piece of the equator, k, how far along it, between 0 and 1): piece
    "H" is the rim of the hole of the ring k, piece "O" the outline from the ring k to the
    next one, both in the counter-clockwise sense of the boundary of the top sheet.
    ``crossings``: how often the equator crosses the beta-curves."""

    def __init__(self, diagram, tries=6, rims=24):
        self.d = d = diagram
        bare = self._map(d)
        best = None
        for choice in self._rim_choices(d, bare, rims):
            m = bare.copy()
            try:
                handles, first = self._rims(d, m, choice)
            except ValueError:
                continue
            if best is not None and first >= best[0]:
                continue
            for plan in self._outlines(d, m, handles)[:tries]:
                # (the rating of a plan is a lower bound for the crossings of its outline)
                if best is not None and first + plan[0] >= best[0]:
                    break
                built = self._build(d, m.copy(), handles, plan)
                if built is not None and (best is None or first + built["crossings"] < best[0]):
                    best = (first + built["crossings"], built)
        if best is None:
            raise ValueError("no equator found")
        self.crossings, best = best
        self.rings, self.phi, self.arcs = best["rings"], best["phi"], best["arcs"]
        self.place = {}                                    # disk -> (place of its ring, "A" or "B")
        for place, (i, first, second) in enumerate(self.rings):
            self.place[first], self.place[second] = (place, "A"), (place, "B")
        self.verify()

    # -- the diagram on the two sheets
    def port(self, e):
        """Where the strand of the dart e passes the belt, on the boundary of a sheet cut
        open along the belts: (sheet, piece, k, how far along the piece).  The pieces
        "A" and "B" are the two sides of the belt of the ring k: "A" is run through from
        the outline to the hole and belongs to the first disk, "B" from the hole to the
        outline and belongs to the second one."""
        place, name = self.place[self.d.vertex_of[e]]
        phi = self.phi[e]
        sheet = "top" if phi < math.pi else "bottom"
        up = phi if phi < math.pi else 2 * math.pi - phi          # the bottom sheet is the mirror image of the top one
        return sheet, name, place, ((math.pi - up) if name == "A" else up) / math.pi

    def stops(self, index):
        """The arc ``d.arcs[index]`` on the sheets: the sheet on which it starts and the
        points of the boundaries of the sheets that it joins, as (piece, k, how far
        along the piece): its exit, the places where it changes sheets, its entry."""
        arc = self.d.arcs[index]
        side, passes = self.arcs[index]
        return side, [self.port(arc["exit"])[1:]] + list(passes) + [self.port(arc["entry"])[1:]]

    def verify(self):
        """Check that the two sheets with their chords are the diagram, and raise a
        ValueError if they are not.  Three things are checked, none of them with the map
        in which the equator was drawn: the chords of a sheet do not cross; around every
        belt the strands lie in the cyclic order of the diagram (seen from outside the
        surface, counter-clockwise around the first disk of every ring, as in the planar
        drawing); and two corners of the diagram lie in the same region of the sheets
        exactly if they lie in the same region of the diagram.  Together this says that
        the surface, cut open along the belts, is the planar diagram, seen from the
        same side."""
        d, g = self.d, len(self.rings)
        other = {"top": "bottom", "bottom": "top"}
        position = lambda piece, k, part: (4 * k + "AHBO".index(piece), part)
        # the chords of the two sheets
        chords = {"top": [], "bottom": []}
        for index, arc in enumerate(d.arcs):
            side, stops = self.stops(index)
            if side != self.port(arc["exit"])[0]:
                raise ValueError("an arc does not start on the sheet of its exit")
            for a, b in zip(stops, stops[1:]):
                chords[side].append((position(*a), position(*b)))
                side = other[side]
            if other[side] != self.port(arc["entry"])[0]:
                raise ValueError("an arc does not end on the sheet of its entry")
        # the boundary of a sheet is cut by the ends of its chords into segments; the
        # segment number i runs from the point number i to the next one
        points, number = {}, {}
        for sheet in chords:
            points[sheet] = sorted(p for chord in chords[sheet] for p in chord)
            number[sheet] = {p: i for i, p in enumerate(points[sheet])}
            if len(number[sheet]) != len(points[sheet]):
                raise ValueError("two chords end at the same point")
            stack, open_chords = [], {}
            for c, (p, q) in enumerate(chords[sheet]):
                open_chords[p] = open_chords[q] = c
            for p in points[sheet]:
                if stack and stack[-1] == open_chords[p]:
                    stack.pop()
                elif open_chords[p] in stack:
                    raise ValueError("two chords of the %s sheet cross" % sheet)
                else:
                    stack.append(open_chords[p])
        parent = {}

        def find(x):
            parent.setdefault(x, x)
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(x, y):
            parent[find(x)] = find(y)

        def segment(sheet, i):
            return (sheet, i % max(len(points[sheet]), 1))

        def segment_at(sheet, p):
            """The segment that holds the point p, which is not the end of a chord."""
            lo, hi = 0, len(points[sheet])
            while lo < hi:
                mid = (lo + hi) // 2
                if points[sheet][mid] < p:
                    lo = mid + 1
                else:
                    hi = mid
            return segment(sheet, lo - 1)

        for sheet in chords:
            for p, q in chords[sheet]:                     # along a chord, with the same region on the left
                union(segment(sheet, number[sheet][p] - 1), segment(sheet, number[sheet][q]))
                union(segment(sheet, number[sheet][q] - 1), segment(sheet, number[sheet][p]))
        # the two sheets meet along the rims of the holes and along the outline
        for k in range(g):
            for piece in "HO":
                code = 4 * k + "AHBO".index(piece)
                parts = sorted(part for (c, part) in points["top"] if c == code)
                if parts != sorted(part for (c, part) in points["bottom"] if c == code):
                    raise ValueError("the sheets do not meet in the same points")
                for a, b in zip([0.0] + parts, parts + [1.0]):
                    union(segment_at("top", (code, (a + b) / 2)), segment_at("bottom", (code, (a + b) / 2)))
        # the cyclic order around the belts: phi grows counter-clockwise around the first
        # disk of a ring and clockwise around the second one
        for v in d.vertices:
            darts = d.vertex_darts[v]
            turns = [(self.phi[darts[(j + 1) % len(darts)]] - self.phi[e]) % (2 * math.pi) for j, e in enumerate(darts)]
            if self.place[v][1] == "B":
                turns = [(-t) % (2 * math.pi) for t in turns]
            if len(darts) > 1 and abs(sum(turns) - 2 * math.pi) > 1e-6:
                raise ValueError("the strands of a handle are not in their cyclic order")
        # the regions: the corner after the dart e, counter-clockwise around its disk.
        # (The boundary of the top sheet runs clockwise around the disks, seen from
        # outside; the bottom sheet is its mirror image.)
        seen = {}
        for e in d.darts:
            sheet, piece, k, part = self.port(e)
            forwards = sheet == "bottom"
            i = number[sheet][position(piece, k, part)]
            here = find(segment(sheet, i if forwards else i - 1))
            f = d.face_of[e]
            there = ("region", d.region_of_face[f]) if f in d.region_of_face else ("face", f)
            if seen.setdefault(("sheets", here), there) != there or seen.setdefault(("diagram", there), here) != here:
                raise ValueError("the regions of the sheets are not the regions of the diagram")

    # -- the planar diagram as a map
    @staticmethod
    def _map(d):
        """The ports (darts) are the vertices; the edges are the arcs and, around every
        disk, the gaps between neighbouring ports.  The cyclic order C runs
        counter-clockwise around every disk of the planar picture, so the half-edge of a
        gap that runs with C has the disk on its left and the one against C the region
        outside."""
        m = _Map()
        arc, go, gi = {}, {}, {}
        for e in d.darts:
            arc[e] = m.half_edge(("port", e), "arc", d.edge_of[e])
            gi[e] = m.half_edge(("port", e), "gap", (e, "disk"))
            go[e] = m.half_edge(("port", d.Cmap[e]), "gap", (e, "whole"))
        for e in d.darts:
            m.pair(go[e], gi[e])
            if e < d.Amap[e]:
                m.pair(arc[e], arc[d.Amap[e]])
        for e in d.darts:
            m.link(gi[e], gi[d.Cmap[e]])
            m.link(go[e], arc[e])
            m.link(arc[e], go[d.Cinv[d.Amap[e]]])
        # faces that F joins are one region of the sphere: a bridge makes them one face
        for region in d.regions:
            anchor = go[d.faces[region[0]][0]]
            for fi in region[1:]:
                m.add_edge(anchor, go[d.faces[fi][0]], "bridge")
        return m

    @staticmethod
    def _gaps(m, v_darts):
        """The pieces of the gaps of a disk on the side of the regions: (dart of the
        gap, part) -> half-edge."""
        darts = set(v_darts)
        return {m.tag[h]: h for h in m.nxt if m.kind[h] == "gap" and m.tag[h][1] != "disk" and m.tag[h][0] in darts}

    def _partner(self, key):
        """The piece of a gap on the other disk of the handle that is glued to this one
        (the gluing turns the cyclic order round)."""
        e, part = key
        d = self.d
        return (d.B(d.Cmap[e]), {"whole": "whole", "low": "high", "high": "low"}[part])

    def _wall(self, m, start, goal, name):
        """Draw a piece of the equator from the gap piece ``start`` to the gap piece
        ``goal`` (half-edges on the side of the regions) along the cheapest way.  Returns
        (vertex on start, vertex on goal, the arcs crossed on the way as vertices) or None."""
        found = m.route(start, goal)
        if found is None:
            return None
        cost, crossed = found
        a, b = ("eq", name, "from"), ("eq", name, "to")

        def cut_gap(h, vertex):
            # h runs from C(e) to e; its first part lies at C(e) ("high"), the second at e
            e, part = m.tag[h]
            rest = m.subdivide(h, vertex)
            if part == "whole":
                m.tag[h], m.tag[rest] = (e, "high"), (e, "low")
            else:
                m.tag[h] = m.tag[rest] = (e, "used")
            m.tag[m.twin[h]] = m.tag[m.twin[rest]] = (e, "disk")
            return h

        corner = cut_gap(start, a)
        vertices = []
        for k, h in enumerate(crossed):
            vertex = ("x", name, k)
            other = m.twin[h]
            m.subdivide(h, vertex)                       # h now ends at the vertex, in this face
            m.add_edge(corner, h, "wall", name)
            # on the other side the half-edge that ends at the vertex is the first part of the twin
            corner = m.twin[m.cont[h]]
            assert m.head(corner) == vertex and other == corner
            vertices.append(vertex)
        last = cut_gap(goal, b)
        m.add_edge(corner, last, "wall", name)
        return a, b, vertices

    def _rim_choices(self, d, m, limit):
        """Ways to choose the rims of the holes: None, which lets ``_rims`` take the
        cheapest rim again and again, and then, for the ``limit`` cheapest combinations,
        the handles with a gap of the disk 2i each, in the order in which their rims are
        to be drawn.  (The rim of the hole of a handle is a way from a gap of its one
        disk to the gap of the other disk that is glued to it.)"""
        yield None
        options = []
        for i in range(d.g):
            gaps = self._gaps(m, d.vertex_darts[2 * i])
            others = self._gaps(m, d.vertex_darts[2 * i + 1])
            found = []
            for key, h in sorted(gaps.items()):
                way = m.route(h, others[self._partner(key)])
                if way is not None:
                    found.append((way[0], i, key))
            options.append(sorted(found))
        combinations = [()]
        for found in options:
            combinations = [chosen + (option,) for chosen in combinations for option in found]
        combinations.sort(key=lambda chosen: (sum(option[0] for option in chosen), chosen))
        for chosen in combinations[:limit]:
            yield [(i, key) for cost, i, key in sorted(chosen)]

    def _rims(self, d, m, choice=None):
        """Draw the rims of the holes into the map: for every handle a cheapest way from
        a gap of the one disk to the gap of the other disk that is glued to it, through
        the gaps of ``choice`` or, without a choice, the cheapest rim of all first,
        then the cheapest one of the handles that are left, and so on.  Returns the
        handles (generator -> gap piece chosen at the disk 2i, ends of the rim, vertices
        on the arcs crossed) and the number of arcs crossed."""
        handles, total = {}, 0
        todo = list(range(d.g))
        while todo:
            if choice is None:
                options = []
                for i in todo:
                    gaps = self._gaps(m, d.vertex_darts[2 * i])
                    others = self._gaps(m, d.vertex_darts[2 * i + 1])
                    for key, h in sorted(gaps.items()):
                        if key[1] != "whole":
                            continue
                        found = m.route(h, others[self._partner(key)])
                        if found is not None:
                            options.append((found[0], i, key))
                if not options:
                    raise ValueError("no equator found")
                cost, i, key = min(options)
            else:
                i, key = choice[d.g - len(todo)]
                gaps = self._gaps(m, d.vertex_darts[2 * i])
                others = self._gaps(m, d.vertex_darts[2 * i + 1])
                found = m.route(gaps[key], others[self._partner(key)])
                if found is None:
                    raise ValueError("no equator found")
                cost = found[0]
            gaps = self._gaps(m, d.vertex_darts[2 * i])
            others = self._gaps(m, d.vertex_darts[2 * i + 1])
            a, b, vertices = self._wall(m, gaps[key], others[self._partner(key)], ("H", i))
            handles[i] = {"key": key, "a": a, "b": b, "vertices": vertices}
            total += cost
            todo.remove(i)
        return handles, total

    def _outlines(self, d, m, handles):
        """Plans for the outline, the best first: the order of the handles, which of the
        two disks of every handle comes first, and for every handle the gap piece
        through which the outline passes its belt.  A plan is rated by the number of
        arcs that the g pieces of the outline cross when each is drawn without regard
        for the others, then by how evenly the ports are divided between top and bottom."""
        g = d.g
        pieces = {}                                    # disk -> {key: half-edge}
        for v in d.vertices:
            pieces[v] = {key: h for key, h in self._gaps(m, d.vertex_darts[v]).items() if key[1] != "used"}
        reach = {}
        for v in d.vertices:
            for key, h in pieces[v].items():
                reach[v, key] = m.distances(h)

        def cost(v, key, w, key2):
            face_of, dist = reach[v, key]
            return dist.get(face_of[pieces[w][key2]])

        def uneven(i, key):
            # the ports of the disk 2i between the rim and the outline, on the two sides
            ring = d.vertex_darts[2 * i]
            n = len(ring)
            at = {e: k for k, e in enumerate(ring)}
            rim, out = handles[i]["key"], key
            between = (at[out[0]] - at[rim[0]]) % n
            if between == 0 and out[1] != "whole":
                # the same gap: its part at the dart comes last on the way round, the other first
                between = n if out[1] == "low" else 0
            return abs(n - 2 * between)

        orders = [[0]] if g == 1 else ([[0, 1]] if g == 2 else [[0, 1, 2], [0, 2, 1]])
        plans = []
        for order in orders:
            for flips in range(2 ** (g - 1)):          # the first handle is not turned round
                turned = [False] + [bool(flips >> k & 1) for k in range(g - 1)]
                ends = []                                # for every place: (handle, first disk, second disk)
                for place, i in enumerate(order):
                    first, second = (2 * i + 1, 2 * i) if turned[place] else (2 * i, 2 * i + 1)
                    ends.append((i, first, second))
                choices = [sorted(pieces[2 * i]) for i, first, second in ends]

                def partner_on(v, i, key):
                    return key if v == 2 * i else self._partner(key)

                def rate(keys):
                    total = 0
                    for place in range(g):
                        i, first, second = ends[place]
                        j, first2, second2 = ends[(place + 1) % g]
                        c = cost(second, partner_on(second, i, keys[place]),
                                 first2, partner_on(first2, j, keys[(place + 1) % g]))
                        if c is None:
                            return None
                        total += c
                    return total

                def all_keys(place=0, chosen=()):
                    if place == g:
                        yield chosen
                        return
                    for key in choices[place]:
                        yield from all_keys(place + 1, chosen + (key,))

                for keys in all_keys():
                    c = rate(keys)
                    if c is not None:
                        balance = sum(uneven(i, key) for (i, first, second), key in zip(ends, keys))
                        plans.append((c, balance, order, turned, keys, ends))
        plans.sort(key=lambda plan: plan[:2] + (plan[2], plan[3], plan[4]))
        return plans

    def _build(self, d, m, handles, plan):
        """Draw the outline of a plan and read off the result."""
        estimate, balance, order, turned, keys, ends = plan
        g = d.g
        key_on = {}
        for (i, first, second), key in zip(ends, keys):
            key_on[2 * i], key_on[2 * i + 1] = key, self._partner(key)
        outline, total = [], 0
        for place in range(g):
            i, first, second = ends[place]
            j, first2, second2 = ends[(place + 1) % g]
            start = self._gaps(m, d.vertex_darts[second])[key_on[second]]
            goal = self._gaps(m, d.vertex_darts[first2])[key_on[first2]]
            found = m.route(start, goal)
            if found is None:
                return None
            total += found[0]
            outline.append(self._wall(m, start, goal, ("O", place)))
        # through the disks: from the outline to the rim of the hole, or back
        def disk_side(vertex):
            # the half-edge on the side of the disk that ends at this vertex of a gap
            for h in m.nxt:
                if m.kind[h] == "gap" and m.tag[h][1] == "disk" and m.head(h) == vertex and m.kind[m.nxt[h]] == "gap":
                    return h
            raise KeyError(vertex)

        rings, chords = [], []
        for place in range(g):
            i, first, second = ends[place]
            rim = handles[i]
            rim_at = {2 * i: rim["a"], 2 * i + 1: rim["b"]}
            comes = outline[(place - 1) % g][1]              # the outline arrives at the first disk
            leaves = outline[place][0]                       # and leaves from the second
            chords.append(m.add_edge(disk_side(comes), disk_side(rim_at[first]), "wall", ("D", first)))
            chords.append(m.add_edge(disk_side(rim_at[second]), disk_side(leaves), "wall", ("D", second)))
            rings.append((i, first, second))
        # the two sides of the equator
        faces, face_of = m.faces()
        side = {face_of[chords[0]]: "top"}
        queue = deque(side)
        while queue:
            f = queue.popleft()
            for h in faces[f]:
                other = face_of[m.twin[h]]
                here = side[f] if m.kind[h] != "wall" else ("bottom" if side[f] == "top" else "top")
                if other not in side:
                    side[other] = here
                    queue.append(other)
                elif side[other] != here:
                    return None                              # not one closed curve
        for chord in chords:
            if side[face_of[chord]] != "top":
                return None
        # where the strands pass the belts
        phi = {}
        for place in range(g):
            i, first, second = ends[place]
            for chord, upwards in ((chords[2 * place], True), (chords[2 * place + 1], False)):
                for half, base in ((chord, 0.0), (m.twin[chord], math.pi)):
                    ports, h = [], m.nxt[half]
                    while h != half:
                        if m.head(h)[0] == "port" and m.kind[m.nxt[h]] != "wall":
                            ports.append(m.head(h)[1])
                        h = m.nxt[h]
                    for k, e in enumerate(ports, 1):
                        t = math.pi * k / (len(ports) + 1)
                        # around the first disk the top half is run through from the rim of
                        # the hole (0) to the outline (pi), around the second one from the
                        # outline to the rim; the bottom halves go on from there
                        phi[e] = base + (t if upwards else math.pi - t)
        for e in d.darts:
            if e not in phi or abs(phi[e] - phi[d.B(e)]) > 1e-9:
                return None
        # the arcs, piece by piece
        where = {}
        for place in range(g):
            i, first, second = ends[place]
            rim = handles[i]["vertices"] if first == 2 * i else handles[i]["vertices"][::-1]
            for k, vertex in enumerate(rim, 1):
                where[vertex] = ("H", place, k / (len(rim) + 1))
            along = outline[place][2]
            for k, vertex in enumerate(along, 1):
                where[vertex] = ("O", place, k / (len(along) + 1))
        arc_of = {}
        for h in m.nxt:
            if m.kind[h] == "arc" and m.org[h][0] == "port":
                arc_of[m.org[h][1]] = h
        arcs = []
        for arc in d.arcs:
            h = arc_of[arc["exit"]]
            start = side[face_of[h]]
            passes = []
            while m.head(h)[0] != "port":
                if m.head(h) in where:                       # (a bridge has no crossings to record)
                    passes.append(where[m.head(h)])
                h = m.cont[h]
            arcs.append((start, passes))
        return {"rings": rings, "phi": phi, "arcs": arcs, "crossings": total}


# --------------------------------------------------------------------------- the surface

THICK = 0.40          # radius of the tubes; the circles they are drawn around have radius 1
SOFT = 0.05           # width of the transition where two rings meet
# the beta-curves spread out evenly (``Bouquet._smooth``)
PUSH = 0.02           # how strongly they push each other apart, compared with the pull that keeps
                      # each of them taut
REACH = 1.2           # how far the push reaches
NEAR = 0.4            # nearer than this, the push is summed point by point
FAR = 4               # further away, over every FAR-th point
SPREAD = 150          # rounds of pushing and pulling, at most
STILL = 0.002         # ... they end earlier when no point moves further sideways than this
DAMP = 1.0            # a point moves this part of the way that a Newton step would take it
STRIDE = 0.5          # but never further than this many times COARSE in one round
COARSE = 0.1          # distance between the points of a curve while they are pushed
AFTER = 12            # rounds of smoothing afterwards (as on the older picture)
GRID = 0.16           # size of the triangles of the mesh of a sheet


class Ring:
    """A ring of the bouquet: a round tube around a circle of radius 1 in the plane
    z = 0.  ``away`` is the direction from the middle of the bouquet to the centre of
    the ring; the belt of the ring is on that side.  (It can stand in for a
    ``pretzel.Hoop``: the arc length s runs once round, from the side of the middle,
    and the belt is at half the length.)"""

    def __init__(self, centre, away, r):
        self.C = centre
        self.e1, self.e2, self.m = away, (-away[1], away[0], 0.0), (0.0, 0.0, 1.0)
        self.rho, self.psi = 1.0, math.pi
        self.r = self.r_foot = r
        self.length, self.neck = 2 * math.pi, 0.5

    def radius(self, s):
        return self.r

    def centre(self, s):
        a = self.psi - s / self.rho
        return tuple(self.C[k] + self.rho * (math.cos(a) * self.e1[k] + math.sin(a) * self.e2[k]) for k in range(3))

    def point(self, s, phi):
        a = self.psi - s / self.rho
        out = tuple(math.cos(a) * self.e1[k] + math.sin(a) * self.e2[k] for k in range(3))
        return tuple(self.C[k] + (self.rho + self.r * math.sin(phi)) * out[k] - self.r * math.cos(phi) * self.m[k]
                     for k in range(3))

    def distance(self, p):
        d = tuple(p[k] - self.C[k] for k in range(3))
        x = d[0] * self.e1[0] + d[1] * self.e1[1]
        y = d[0] * self.e2[0] + d[1] * self.e2[1]
        return math.hypot(math.hypot(x, y) - self.rho, d[2]), (self.psi - math.atan2(y, x)) * self.rho

    def belt(self, phi):
        """The point of the belt at the angle phi around the tube: 0 at the hole, pi at the
        outline, pi / 2 on top."""
        return tuple(self.C[k] + (self.rho - self.r * math.cos(phi)) * self.e1[k] + self.r * math.sin(phi) * self.m[k]
                     for k in range(3))


def _rings(g, r=THICK):
    """The g rings in their places, counter-clockwise: for g = 2 side by side, the first
    one on the left; for g = 3 the first one at the back and the others in front of it,
    left and right.  Neighbouring rings touch: the circles in their middles meet in a
    point."""
    far = 0.0 if g == 1 else 1.0 / math.sin(math.pi / g) if g > 2 else 1.0
    rings = []
    for k in range(g):
        angle = (math.pi if g == 2 else math.pi / 2) + 2 * math.pi * k / g
        away = (math.cos(angle), math.sin(angle), 0.0)
        rings.append(Ring((far * away[0], far * away[1], 0.0), away, r))
    return rings


class Sheet:
    """The top sheet of the surface, cut open along the belts: a triangle mesh of it and
    a one-to-one map from the round disk of radius 1 onto it.

    The boundary of the cut sheet runs, counter-clockwise seen from above and for every
    ring k in turn, along these pieces: "A", the belt from the outline to the hole;
    "H", the rim of the hole; "B", the belt back to the outline; "O", the outline to the
    next ring.  It is laid on the unit circle by its length.  Inside, every corner of
    the mesh is put at the average of its neighbours, weighted by one over their
    distances (a harmonic map); with the boundary on a circle no triangle is turned
    over, so the map is one-to-one."""

    _made = {}

    @classmethod
    def of(cls, surface):
        """The sheet of this surface; it is made once for every genus."""
        key = (len(surface.places), surface.places[0].r, surface.blend, GRID)
        if key not in cls._made:
            cls._made[key] = cls(surface)
        return cls._made[key]

    def __init__(self, surface, h=None):
        h = h or GRID
        places = surface.places
        r = places[0].r
        reach = max(math.hypot(ring.C[0], ring.C[1]) for ring in places) + 1.0 + r + 2 * h
        n, nz = int(math.ceil(reach / h)), int(math.ceil((r + 0.3) / h))
        # The grid has the plane z = 0 as one of its planes, so no triangle crosses it.
        # Sideways it is moved a little, so that it is in no special place with respect
        # to the rings (a corner of the grid exactly on the surface would be one)
        dx, dy = 0.37 * h, 0.21 * h
        vertices, triangles = pretzel._marching_tetrahedra(
            surface.field, ((dx - n * h, dx + n * h), (dy - n * h, dy + n * h), (-nz * h, nz * h)), h)
        triangles = [t for t in triangles if min(vertices[v][2] for v in t) >= 0.0 and max(vertices[v][2] for v in t) > 0.0]
        V = [tuple(p) for p in vertices]
        T = self._oriented(V, triangles, surface)
        side = {}                                         # corner on a belt -> (place, "A" or "B")
        for k, ring in enumerate(places):
            far = _dot(ring.C, ring.e1)
            T = self._split(V, T, ring.e2, lambda p, ring=ring, far=far: _dot(p, ring.e1) > far)
            on_belt = {v for t in T for v in t
                       if abs(_dot(V[v], ring.e2)) < 1e-9 and _dot(V[v], ring.e1) > far}
            twin = {}
            for v in sorted(on_belt):
                twin[v] = len(V)
                V.append(V[v])
                side[v], side[twin[v]] = (k, "A"), (k, "B")
            cut = []
            for t in T:
                middle = tuple(sum(V[v][i] for v in t) / 3 for i in range(3))
                if _dot(middle, ring.e1) > far and _dot(middle, ring.e2) > 0:
                    t = tuple(twin.get(v, v) for v in t)
                cut.append(t)
            T = cut
        self.V, self.T = V, T
        # the boundary, counter-clockwise: the sheet lies on the left of its directed edges
        directed = {(t[i], t[(i + 1) % 3]) for t in T for i in range(3)}
        after = {}
        for a, b in directed:
            if (b, a) not in directed:
                if a in after:
                    raise ValueError("the sheet is not a disk")
                after[a] = b
        ring0 = places[0]
        start = max((v for v in after if side.get(v) == (0, "A") and V[v][2] == 0.0),
                    key=lambda v: _dot(V[v], ring0.e1))
        loop, v = [], start
        while True:
            loop.append(v)
            v = after[v]
            if v == start:
                break
        if len(loop) != len(after):
            raise ValueError("the sheet is not a disk")
        along = [0.0]
        for a, b in zip(loop, loop[1:] + loop[:1]):
            along.append(along[-1] + math.dist(V[a], V[b]))
        total = along[-1]
        self.loop = loop
        self.angle = [2 * math.pi * s / total for s in along]          # of loop[k]; one more for the way round
        # the pieces of the boundary, as ranges of positions in the loop
        g = len(places)
        first, last = {}, {}
        for pos, v in enumerate(loop):
            if v in side:
                first.setdefault(side[v], pos)
                last[side[v]] = pos
        self.pieces = {}
        for k in range(g):
            self.pieces["A", k] = (first[k, "A"], last[k, "A"])
            self.pieces["H", k] = (last[k, "A"], first[k, "B"])
            self.pieces["B", k] = (first[k, "B"], last[k, "B"])
            self.pieces["O", k] = (last[k, "B"], first[(k + 1) % g, "A"] if k + 1 < g else len(loop))
        for (name, k), (lo, hi) in self.pieces.items():
            inside = [side.get(loop[pos]) for pos in range(lo + 1, hi)]
            if not lo < hi or any(s != ((k, name) if name in "AB" else None) for s in inside):
                raise ValueError("the boundary of the sheet does not run as expected")
        self._flatten()

    @staticmethod
    def _oriented(V, triangles, surface):
        """The triangles with their corners in the order that is counter-clockwise seen
        from outside.  The order is carried from every triangle to its neighbours (a
        thin triangle does not show reliably which way it faces), and which of the two
        ways is the right one is read off from all triangles together."""
        across = {}
        for k, t in enumerate(triangles):
            for i in range(3):
                a, b = t[i], t[(i + 1) % 3]
                across.setdefault((min(a, b), max(a, b)), []).append(k)
        T = [tuple(t) for t in triangles]
        seen, agreement = [False] * len(T), 0.0
        for first in range(len(T)):
            if seen[first]:
                continue
            seen[first], part, queue = True, [first], deque([first])
            while queue:
                k = queue.popleft()
                t = T[k]
                for i in range(3):
                    a, b = t[i], t[(i + 1) % 3]
                    for other in across[min(a, b), max(a, b)]:
                        if not seen[other]:
                            o = T[other]
                            if any((o[j], o[(j + 1) % 3]) == (a, b) for j in range(3)):      # the same way round: turn it
                                T[other] = (o[0], o[2], o[1])
                            seen[other] = True
                            part.append(other)
                            queue.append(other)
            for k in part:
                a, b, c = T[k]
                normal = _cross(_add(V[b], V[a], -1.0), _add(V[c], V[a], -1.0))
                middle = tuple((V[a][i] + V[b][i] + V[c][i]) / 3 for i in range(3))
                agreement -= _dot(normal, _unit(surface.gradient(middle)))               # the field is larger inside
            if agreement < 0:
                for k in part:
                    T[k] = (T[k][0], T[k][2], T[k][1])
            agreement = 0.0
        return T

    @staticmethod
    def _split(V, T, normal, where):
        """Split the triangles that the plane through 0 with this normal crosses, where
        ``where`` holds for their middles, so that afterwards none crosses it."""
        height = {}

        def above(v):
            if v not in height:
                s = _dot(V[v], normal)
                height[v] = 0.0 if abs(s) < 1e-9 else s
            return height[v]

        made = {}

        def between(a, b):
            key = (min(a, b), max(a, b))
            if key not in made:
                t = above(a) / (above(a) - above(b))
                p = _add(_scale(V[a], 1 - t), V[b], t)
                p = _add(p, normal, -_dot(p, normal))          # exactly on the plane
                made[key] = len(V)
                V.append(p)
                height[made[key]] = 0.0
            return made[key]

        out = []
        for t in T:
            middle = tuple(sum(V[v][i] for v in t) / 3 for i in range(3))
            s = [above(v) for v in t]
            if not where(middle) or min(s) >= 0 or max(s) <= 0:
                out.append(t)
                continue
            for turn in range(3):
                a, b, c = t[turn], t[(turn + 1) % 3], t[(turn + 2) % 3]
                sa, sb, sc = above(a), above(b), above(c)
                if sa == 0 and sb * sc < 0:                   # the plane runs through the corner a
                    m = between(b, c)
                    out += [(a, b, m), (a, m, c)]
                    break
                if sa * sb < 0 and sa * sc < 0:               # a alone on its side
                    m, n = between(a, b), between(a, c)
                    out += [(a, m, n), (m, b, c), (m, c, n)]
                    break
            else:
                raise ValueError("a triangle could not be split")
        return out

    def _flatten(self):
        """The harmonic map: ``self.flat[v]`` is the point of the round disk for the corner v."""
        V, T, loop = self.V, self.T, self.loop
        flat = {v: (math.cos(a), math.sin(a)) for v, a in zip(loop, self.angle)}
        weight = {}
        for t in T:
            for i in range(3):
                a, b = t[i], t[(i + 1) % 3]
                weight.setdefault(a, {})[b] = weight.setdefault(b, {}).setdefault(a, 1.0 / max(math.dist(V[a], V[b]), 1e-6))
        inner = sorted(v for v in weight if v not in flat)
        index = {v: k for k, v in enumerate(inner)}
        # both coordinates at once, as a complex number
        rows = [(sum(weight[v].values()), [(index[w], x) for w, x in weight[v].items() if w in index]) for v in inner]
        rhs = [sum(x * complex(*flat[w]) for w, x in weight[v].items() if w in flat) for v in inner]
        for v, z in zip(inner, self._solve(rows, rhs)):
            flat[v] = (z.real, z.imag)
        self.flat = flat
        # for looking up the triangle of a point of the disk
        self.cells, self.per = {}, 40
        for k, t in enumerate(T):
            xs, ys = [flat[v][0] for v in t], [flat[v][1] for v in t]
            for i in range(self._cell(min(xs)), self._cell(max(xs)) + 1):
                for j in range(self._cell(min(ys)), self._cell(max(ys)) + 1):
                    self.cells.setdefault((i, j), []).append(k)

    def _cell(self, x):
        return int(math.floor((x + 1.0) / 2.0 * self.per))

    @staticmethod
    def _solve(rows, rhs):
        """Solve (diagonal - neighbours) x = rhs by conjugate gradients; the system is
        symmetric and positive definite.  Every unknown is measured in units of one
        over the root of its diagonal entry, which makes up for the very different
        weights of short and long edges."""
        n = len(rows)
        scale = [1.0 / math.sqrt(d) for d, near in rows]
        near = [[(j, w * scale[k] * scale[j]) for j, w in close] for k, (d, close) in enumerate(rows)]
        x = [0j] * n
        residual = [b * s for b, s in zip(rhs, scale)]
        direction = list(residual)
        rr = sum(abs(v) ** 2 for v in residual)
        goal = 1e-16 * max(rr, 1e-300)
        Sheet.rounds = 0
        for _ in range(4 * n):
            if rr <= goal:
                break
            Sheet.rounds += 1
            image = [direction[k] - sum([w * direction[j] for j, w in close]) for k, close in enumerate(near)]
            step = rr / sum([(a.conjugate() * b).real for a, b in zip(direction, image)])
            x = [a + step * b for a, b in zip(x, direction)]
            residual = [a - step * b for a, b in zip(residual, image)]
            new = sum([abs(v) ** 2 for v in residual])
            ratio = new / rr
            direction = [a + ratio * b for a, b in zip(residual, direction)]
            rr = new
        return [a * s for a, s in zip(x, scale)]

    def on_boundary(self, name, k, part):
        """The point of the boundary piece (name, k) at the fraction ``part`` of its
        length: (its angle on the unit circle, the point of the sheet)."""
        lo, hi = self.pieces[name, k]
        angle = self.angle[lo] + part * (self.angle[hi] - self.angle[lo])
        pos = lo
        while pos + 1 < hi and self.angle[pos + 1] < angle:
            pos += 1
        t = (angle - self.angle[pos]) / max(self.angle[pos + 1] - self.angle[pos], 1e-12)
        a, b = self.V[self.loop[pos]], self.V[self.loop[(pos + 1) % len(self.loop)]]
        return angle, _add(_scale(a, 1 - t), b, t)

    def at(self, q):
        """The point of the sheet for the point q of the round disk, or None if q is not
        in a triangle of the flattened mesh (very near the boundary)."""
        best = None
        for k in self.cells.get((self._cell(q[0]), self._cell(q[1])), ()):
            a, b, c = (self.flat[v] for v in self.T[k])
            det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])
            if abs(det) < 1e-18:
                continue
            u = ((q[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (q[1] - a[1])) / det
            w = ((b[0] - a[0]) * (q[1] - a[1]) - (q[0] - a[0]) * (b[1] - a[1])) / det
            lowest = min(u, w, 1 - u - w)
            if best is None or lowest > best[0]:
                best = (lowest, k, u, w)
        if best is None or best[0] < -1e-6:
            return None
        lowest, k, u, w = best
        pa, pb, pc = (self.V[v] for v in self.T[k])
        return tuple((1 - u - w) * pa[i] + u * pb[i] + w * pc[i] for i in range(3))

    @staticmethod
    def chord(a, b, step=0.04):
        """Points of the circle through the points of the unit circle at the angles a and
        b that meets the unit circle at right angles, from the one to the other (both
        left out).  Two such chords cross only if their ends alternate around the circle."""
        p, q = (math.cos(a), math.sin(a)), (math.cos(b), math.sin(b))
        dot = p[0] * q[0] + p[1] * q[1]
        if dot < -0.999:                                   # (nearly) a diameter
            n = max(2, int(2 / step))
            return [((1 - k / n) * p[0] + k / n * q[0], (1 - k / n) * p[1] + k / n * q[1]) for k in range(1, n)]
        centre = ((p[0] + q[0]) / (1 + dot), (p[1] + q[1]) / (1 + dot))
        radius = math.hypot(p[0] - centre[0], p[1] - centre[1])
        start = math.atan2(p[1] - centre[1], p[0] - centre[0])
        turn = (math.atan2(q[1] - centre[1], q[0] - centre[0]) - start + math.pi) % (2 * math.pi) - math.pi
        n = max(2, int(abs(turn) * radius / step))
        return [(centre[0] + radius * math.cos(start + turn * k / n), centre[1] + radius * math.sin(start + turn * k / n))
                for k in range(1, n)]


class Bouquet(pretzel.Pretzel):
    """The diagram on the bouquet of g equal rings (g at most 3): the surface, the belts
    as alpha-curves and the beta-curves, with everything else that ``pretzel.Pretzel``
    offers (the web page, the window, the arrow heads).  ``equator`` is the equator of
    the diagram that was used, ``hoops[i]`` the ring of the generator i.  Every
    beta-curve is a closed chain of arcs, one for every letter of the relator: from the
    belt that the letter passes to the belt of the next letter."""

    rings = True
    squash = 1.0          # the tubes are round
    blend = SOFT
    body = False          # there is no body: the rings meet in the middle
    flat = True

    def __init__(self, diagram):
        d = self.d = diagram
        if not 1 <= d.g <= 3:
            raise ValueError("the bouquet of rings needs genus 1, 2 or 3")
        self.equator = eq = Equator(d)
        self.places = _rings(d.g)
        self.hoops = [None] * d.g
        for place, (i, first, second) in enumerate(eq.rings):
            self.hoops[i] = self.places[place]
        sheet = self.sheet = Sheet.of(self)
        self.alpha = [self._belt(i) for i in range(d.g)]
        self.beta = [[] for _ in d.rels]
        for index, arc in enumerate(d.arcs):
            side, stops = eq.stops(index)
            # the points of the boundaries of the sheets that the arc joins: where it
            # leaves a belt, where it changes sheets, where it reaches a belt
            ends = [sheet.on_boundary(*stop) for stop in stops]
            ends = [(angle, self.project(point)) for angle, point in ends]
            for at, e in ((0, arc["exit"]), (-1, arc["entry"])):
                place = eq.place[d.vertex_of[e]][0]
                ends[at] = (ends[at][0], self.project(self.places[place].belt(eq.phi[e])))
            points = [ends[0][1]]
            for (a, start), (b, end) in zip(ends, ends[1:]):
                points += self._chord(a, b, start, end, side == "bottom")
                points.append(end)
                side = "bottom" if side == "top" else "top"
            self.beta[arc["rel"]].append({"kind": "arc", "index": index, "points": points, "closing": arc["closing"]})
        for pieces in self.beta:
            for piece, following in zip(pieces, pieces[1:] + pieces[:1]):
                if math.dist(piece["points"][-1], following["points"][0]) > 1e-6:
                    raise ValueError("the pieces of a curve do not meet at the belt")
                following["points"][0] = piece["points"][-1]
        # The curves are spread out and smoothed.  Should that go wrong, they are only
        # smoothed, as on the older picture
        drawn = [[dict(piece, points=list(piece["points"])) for piece in pieces] for pieces in self.beta]
        self.spread = True
        self._smooth()
        if not self._fine():
            self.beta, self.spread = drawn, False
            pretzel.Pretzel._smooth(self)
            if not self._fine():
                raise ValueError("the curves could not be drawn on the rings")

    def _fine(self):
        """Whether the curves as they are drawn pass the belts as their relators say (the
        smoothing must not have pulled a curve over a belt) and keep apart (two curves
        that cross come closer than this)."""
        d = self.d
        for r, pieces in enumerate(self.beta):
            for i in range(d.g):
                if self.passages(r, i) != sum(1 for letter in d.rels[r] if letter in d.gens[i]):
                    return False
        return self.apart() > 2 * pretzel.TUBE

    # -- the curves push each other apart
    def _smooth(self):
        """Spread the beta-curves evenly over the surface, then smooth them.

        The curves are treated as if they carried an electric charge: every point is
        pushed away from the points of the other curves (and of its own curve further
        along it) by a force that falls off as one over the square of the distance and
        fades out at the distance REACH.  At the same time every curve is pulled taut,
        like a rubber band.  So the curves spread out over the room they have until
        they lie evenly side by side where they run in parallel; the pull keeps them
        smooth and keeps a curve that has room from wandering.  The points where a
        curve passes a belt stay on the belt and move along it, so the passages along
        a belt spread out evenly as well.  No point moves further than 0.4 of its
        distance from the nearest other curve in one round, so the curves cannot pass
        through each other.  Afterwards the curves are smoothed as on the older
        picture, with fewer rounds (``pretzel.Pretzel._smooth``)."""
        d = self.d
        curves, marks, pins = [], [], []
        for pieces in self.beta:
            points, starts = [], []
            for piece in pieces:
                starts.append(len(points))
                points += piece["points"][:-1]
            points, starts = self._even_pieces(points, starts, COARSE)
            curves.append(points)
            marks.append(starts)
            pins.append([self.hoops[d.vertex_of[d.arcs[piece["index"]]["exit"]] // 2] for piece in pieces])
        self._spread(curves, marks, pins)
        for c, pieces in enumerate(self.beta):
            points, starts = self._even_pieces(curves[c], marks[c], pretzel.SPACING)
            for k, piece in enumerate(pieces):
                end = starts[k + 1] if k + 1 < len(starts) else len(points)
                piece["points"] = [points[i % len(points)] for i in range(starts[k], end + 1)]
        rounds = pretzel.SMOOTHING
        pretzel.SMOOTHING = AFTER
        try:
            pretzel.Pretzel._smooth(self)
        finally:
            pretzel.SMOOTHING = rounds

    @staticmethod
    def _even_pieces(points, starts, spacing):
        """The closed curve with the points of every piece at equal distances, about
        ``spacing`` apart; the pieces begin at the same points as before (on the belts).
        Returns the new points and the indices at which the pieces begin."""
        out, new = [], []
        n = len(points)
        for k, s in enumerate(starts):
            end = starts[k + 1] if k + 1 < len(starts) else n
            piece = [points[i % n] for i in range(s, end + 1)]
            along = [0.0]
            for p, q in zip(piece, piece[1:]):
                along.append(along[-1] + math.dist(p, q))
            m = max(2, int(math.ceil(along[-1] / spacing)))
            new.append(len(out))
            j = 0
            for t in range(m):
                target = along[-1] * t / m
                while j < len(piece) - 2 and along[j + 1] < target:
                    j += 1
                step = along[j + 1] - along[j]
                u = (target - along[j]) / step if step > 0 else 0.0
                out.append(_add(_scale(piece[j], 1 - u), piece[j + 1], u))
        return out, new

    def _spread(self, curves, marks, pins, rounds=None):
        """The rounds of pushing and pulling (see ``_smooth``), on the curves (lists of
        points, changed in place) whose pieces begin at the points ``marks`` on the belts
        of the rings ``pins``.

        Every point carries the charge of its piece of curve.  The push of the points
        nearer than NEAR is summed point by point; the push from further away (up to
        REACH) is summed over every FAR-th point only, with FAR times the charge, and
        found anew every FAR rounds only: it hardly changes from one round to the next.
        A point moves by its force divided by how fast the force changes when it moves
        (a Newton step, damped by half): where curves are close, the push changes fast
        and a large force moves a point only a little, so the points do not overshoot
        and the curves do not begin to wave; where they are far apart, the pull decides."""
        rounds = SPREAD if rounds is None else rounds
        self.rounds = 0
        reach2, near2 = REACH * REACH, NEAR * NEAR
        close = 3 * COARSE
        push, push_far = PUSH * COARSE, PUSH * FAR * COARSE
        furthest = STRIDE * COARSE
        up, far = {}, {}

        def cells(points_of, size):
            grid = {}
            for c, i, p in points_of:
                grid.setdefault((int(math.floor(p[0] / size)), int(math.floor(p[1] / size)),
                                 int(math.floor(p[2] / size))), []).append((c, i, p[0], p[1], p[2]))
            return grid

        around = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)]

        for done in range(rounds):
            if done % 10 == 9:
                for c in range(len(curves)):
                    curves[c], marks[c] = self._even_pieces(curves[c], marks[c], COARSE)
                up, far = {}, {}
            grid = cells(((c, i, p) for c, points in enumerate(curves) for i, p in enumerate(points)), NEAR)
            if not far or done % FAR == 0:
                sparse = cells(((c, i, p) for c, points in enumerate(curves) for i, p in enumerate(points) if i % FAR == 0),
                               REACH)
                far = {}
            ownership = []
            for c, points in enumerate(curves):
                n = len(points)
                length = sum(math.dist(p, q) for p, q in zip(points, points[1:] + points[:1]))
                ownership.append((n, int(math.ceil(1.5 * NEAR * n / length))))
            moves, moved = [], 0.0
            for c, points in enumerate(curves):
                n, own = ownership[c]
                pinned = dict(zip(marks[c], pins[c]))
                for i, p in enumerate(points):
                    a, b = points[i - 1], points[(i + 1) % n]
                    # the pull, with the stiffness 1
                    fx = 0.5 * (a[0] + b[0]) - p[0]
                    fy = 0.5 * (a[1] + b[1]) - p[1]
                    fz = 0.5 * (a[2] + b[2]) - p[2]
                    stiff = 1.0
                    room = float("inf")
                    px, py, pz = p
                    kx, ky, kz = int(math.floor(px / NEAR)), int(math.floor(py / NEAR)), int(math.floor(pz / NEAR))
                    for dx, dy, dz in around:
                        bucket = grid.get((kx + dx, ky + dy, kz + dz))
                        if bucket is None:
                            continue
                        for c2, j, qx, qy, qz in bucket:
                            if c2 == c:
                                gap = i - j
                                if gap < 0:
                                    gap = -gap
                                if gap <= own or n - gap <= own:
                                    continue
                            ex, ey, ez = px - qx, py - qy, pz - qz
                            r2 = ex * ex + ey * ey + ez * ez
                            if r2 >= near2:
                                continue
                            r = math.sqrt(r2) + 1e-12
                            if r < close:
                                other = curves[c2]
                                q, nxt = other[j], other[(j + 1) % len(other)]
                                room = min(room, pretzel._point_segment(p, q, nxt)[0],
                                           pretzel._point_segment(q, a, p)[0], pretzel._point_segment(q, p, b)[0])
                            w = 1.0 - r2 / reach2
                            s = push * w * w / (r2 * r)
                            fx += s * ex
                            fy += s * ey
                            fz += s * ez
                            stiff += 2.0 * s / r
                    if (c, i) not in far:
                        gx = gy = gz = k = 0.0
                        kx, ky, kz = int(math.floor(px / REACH)), int(math.floor(py / REACH)), int(math.floor(pz / REACH))
                        for dx, dy, dz in around:
                            bucket = sparse.get((kx + dx, ky + dy, kz + dz))
                            if bucket is None:
                                continue
                            for c2, j, qx, qy, qz in bucket:
                                ex, ey, ez = px - qx, py - qy, pz - qz
                                r2 = ex * ex + ey * ey + ez * ez
                                if r2 < near2 or r2 >= reach2:
                                    continue
                                if c2 == c:
                                    gap = i - j
                                    if gap < 0:
                                        gap = -gap
                                    if gap <= own or n - gap <= own:
                                        continue
                                r = math.sqrt(r2)
                                w = 1.0 - r2 / reach2
                                s = push_far * w * w / (r2 * r)
                                gx += s * ex
                                gy += s * ey
                                gz += s * ez
                                k += 2.0 * s / r
                        far[c, i] = (gx, gy, gz, k)
                    gx, gy, gz, k = far[c, i]
                    fx, fy, fz, stiff = fx + gx, fy + gy, fz + gz, stiff + k
                    fx, fy, fz = DAMP * fx / stiff, DAMP * fy / stiff, DAMP * fz / stiff
                    if (c, i) not in up:
                        g = self.gradient(p)
                        slope = math.sqrt(g[0] ** 2 + g[1] ** 2 + g[2] ** 2)
                        up[c, i] = ((-g[0] / slope, -g[1] / slope, -g[2] / slope), slope) if slope > 1e-9 else None
                    normal = up[c, i]
                    if normal is not None:
                        (nx, ny, nz), slope = normal
                        t = fx * nx + fy * ny + fz * nz
                        fx, fy, fz = fx - t * nx, fy - t * ny, fz - t * nz
                    limit = min(furthest, 0.4 * room)
                    ring = pinned.get(i)
                    if ring is not None:
                        # along the belt only: phi grows in the direction u
                        phi = self._belt_angle(ring, p)
                        u = _add(_scale(ring.e1, math.sin(phi)), ring.m, math.cos(phi))
                        along = max(-limit, min(limit, fx * u[0] + fy * u[1] + fz * u[2]))
                        moves.append((c, i, ("belt", ring, phi + along / ring.r)))
                        moved = max(moved, abs(along))
                        continue
                    size = math.sqrt(fx * fx + fy * fy + fz * fz)
                    if size > limit:
                        fx, fy, fz = fx * limit / size, fy * limit / size, fz * limit / size
                    moves.append((c, i, (p[0] + fx, p[1] + fy, p[2] + fz)))
                    # how far it moves sideways (moving along the curve changes nothing)
                    tx, ty, tz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
                    t = (fx * tx + fy * ty + fz * tz) / max(tx * tx + ty * ty + tz * tz, 1e-18)
                    moved = max(moved, math.sqrt((fx - t * tx) ** 2 + (fy - t * ty) ** 2 + (fz - t * tz) ** 2))
            for c, i, q in moves:
                if q[0] == "belt":
                    ring, phi = q[1], q[2]
                    curves[c][i] = self.project(ring.belt(phi))
                    continue
                normal = up[c, i]
                if normal is None:
                    curves[c][i] = q
                    continue
                (nx, ny, nz), slope = normal
                lift = max(-furthest, min(furthest, pretzel.LIFT + self.field(q) / slope))
                curves[c][i] = (q[0] + lift * nx, q[1] + lift * ny, q[2] + lift * nz)
            self.rounds = done + 1
            if moved < STILL:
                break

    @staticmethod
    def _belt_angle(ring, p):
        """The angle phi of the point of the belt of the ring nearest to p (see ``Ring.belt``)."""
        v = (p[0] - ring.C[0] - ring.rho * ring.e1[0], p[1] - ring.C[1] - ring.rho * ring.e1[1], p[2] - ring.C[2])
        return math.atan2(_dot(v, ring.m), -_dot(v, ring.e1))

    def passages(self, r, i):
        """How often the curve of the relator r passes the belt of the ring of the generator i."""
        ring = self.hoops[i]
        side = []
        for piece in self.beta[r]:
            for p in piece["points"][:-1]:
                dist, s = ring.distance(p)
                near = dist < 1.5 * ring.r and 0.2 < s / ring.length < 0.8
                side.append((s > ring.length / 2) if near else None)
        return sum(1 for x, y in zip(side, side[1:] + side[:1]) if x is not None and y is not None and x != y)

    def apart(self, along=0.2):
        """The least distance between a point of a beta-curve and a segment of a
        beta-curve that is not near it on its own curve (nearer than ``along``,
        measured along the curve)."""
        closed = [[p for piece in pieces for p in piece["points"][:-1]] for pieces in self.beta]
        cell = 0.2

        def box(p):
            return (int(math.floor(p[0] / cell)), int(math.floor(p[1] / cell)), int(math.floor(p[2] / cell)))

        segments = {}
        for c, curve in enumerate(closed):
            for j, (a, b) in enumerate(zip(curve, curve[1:] + curve[:1])):
                segments.setdefault(box(a), []).append((c, j, a, b))
        least = float("inf")
        for c, curve in enumerate(closed):
            length = sum(math.dist(p, q) for p, q in zip(curve, curve[1:] + curve[:1]))
            next_to = math.ceil(along * len(curve) / length)
            for i, p in enumerate(curve):
                x, y, z = box(p)
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for dz in (-1, 0, 1):
                            for c2, j, a, b in segments.get((x + dx, y + dy, z + dz), ()):
                                if c2 == c and min((i - j) % len(curve), (j + 1 - i) % len(curve)) <= next_to:
                                    continue
                                if abs(p[0] - a[0]) < cell and abs(p[1] - a[1]) < cell and abs(p[2] - a[2]) < cell:
                                    least = min(least, pretzel._point_segment(p, a, b)[0])
        return least

    def _label_place(self, p):
        """The label of a curve stands a little outside the surface."""
        return _add(p, _unit(self.gradient(p)), -0.14)

    def _chord(self, a, b, start, end, below):
        """The piece of a curve between two points of the boundary of a sheet (at the
        angles a and b of the round disk; ``start`` and ``end`` in space): the points
        between them.  More points are taken where the map stretches the chord."""
        def place(q):
            p = self.sheet.at(q)
            if p is None:
                return None
            return self.project((p[0], p[1], -p[2]) if below else p)

        chord = [q for q in Sheet.chord(a, b) if math.hypot(q[0], q[1]) < 0.999]
        placed = [(q, place(q)) for q in chord]
        placed = [(q, p) for q, p in placed if p is not None]
        for _ in range(4):
            fine = []
            for (q, p), (q2, p2) in zip(placed, placed[1:]):
                fine.append((q, p))
                if math.dist(p, p2) > 2 * pretzel.SPACING:
                    middle = self._between(q, q2, a, b)
                    image = place(middle)
                    if image is not None:
                        fine.append((middle, image))
            fine += placed[-1:]
            if len(fine) == len(placed):
                break
            placed = fine
        return [p for q, p in placed]

    @staticmethod
    def _between(q, q2, a, b):
        """The point of the chord from the angle a to the angle b half way between its
        points q and q2."""
        p, e = (math.cos(a), math.sin(a)), (math.cos(b), math.sin(b))
        dot = p[0] * e[0] + p[1] * e[1]
        middle = ((q[0] + q2[0]) / 2, (q[1] + q2[1]) / 2)
        if dot < -0.999:
            return middle
        centre = ((p[0] + e[0]) / (1 + dot), (p[1] + e[1]) / (1 + dot))
        radius = math.hypot(p[0] - centre[0], p[1] - centre[1])
        away = (middle[0] - centre[0], middle[1] - centre[1])
        length = math.hypot(away[0], away[1])
        return (centre[0] + radius * away[0] / length, centre[1] + radius * away[1] / length)

    def bounds(self):
        return max(math.hypot(ring.C[0], ring.C[1]) for ring in self.places) + 1.0 + self.places[0].r + 0.25

    def mesh(self, h=0.15):
        """Triangle mesh of the surface: (vertices, triangles).  (The surface is flat, so
        the grid need not be as high as it is wide.)"""
        reach, high = self.bounds(), self.places[0].r + 0.3
        return pretzel._marching_tetrahedra(self.field, ((-reach, reach), (-reach, reach), (-high, high)), h)
