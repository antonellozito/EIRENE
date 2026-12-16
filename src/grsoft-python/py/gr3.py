"""The 3D surfaces of Eirene: nets of points turned in space, drawn with
hidden lines, in a box with axes.

Like gr.py with 32 bit reals in a fixed order of operations. The hidden
lines are found for many pairs of a line and a face at once.
"""

import math

import numpy as np

from .axes import whole_part
from .gks import F, ONE, ZERO
from .numbers import fixed, whole
from .page import XMAXCM, YMAXCM

# heights between these two mark points that are not there
BLIND = F(-75.7501e20), F(-75.7499e20)
BOX = ((0, 4), (1, 5), (3, 7), (2, 6), (0, 2), (4, 6), (5, 7), (1, 3),
       (0, 1), (4, 5), (6, 7), (2, 3))   # edges of the box along x, y, z
CHUNK = 2000                             # lines taken at once
BLOCK = 2000000                          # pairs of line and face at once


def _shown(z):
    return (z < BLIND[0]) | (z > BLIND[1])


def _style(colour):
    """Pen and line width from the colour number of a surface."""
    pen = min(max(int(math.fmod(colour + 4000, 2000)), 1), 8)
    spots = (min(max(int((colour + 2000) / 2000), 0), 8) * 2
             + 16 * min(max(colour, 0), 1))
    return pen, spots


class Surface:
    """Lines (pairs of points, with the faces on both sides, -1 for none)
    drawn with one pen."""

    def __init__(self, pen, spots, lines, sides):
        self.pen, self.spots = pen, spots
        self.lines = lines
        self.sides = np.array([sides.max(0), sides.min(0)])


class Space:
    """What GR3DIM to GR3ROT build up and GR3PLO draws."""

    def __init__(self, workspace):
        self.room = workspace // 46       # most faces, as many as points
        self.points = np.zeros((3, 0), dtype=F)
        self.faces = np.zeros((4, 0), dtype=np.int64)
        self.surfaces = []
        self.axes = None

    def net(self, x, y, z, faces, colour):
        """GR3NET and GR3NT1: a surface through the points x, y, z (ni, nj).
        """
        ni, nj = z.shape
        pen, spots = _style(colour)
        if colour < -2000:
            spots = 14
        first, first_face = self.points.shape[1], self.faces.shape[1]
        points = np.array([x.ravel(), y.ravel(), z.ravel()], dtype=F)
        number = np.arange(ni * nj).reshape(ni, nj) + first
        shown = _shown(points[2]).reshape(ni, nj)
        wires = faces % 2 == 0
        face = np.full((ni + 1, nj + 1), -1, dtype=np.int64)
        if not wires:
            corners = (number[:-1, :-1], number[1:, :-1], number[1:, 1:],
                       number[:-1, 1:])
            new = np.array([c.ravel() for c in corners]).reshape(4, -1)
            if not shown.all():
                whole_face = (shown[:-1, :-1] & shown[1:, :-1]
                              & shown[1:, 1:] & shown[:-1, 1:])
                new[:, ~whole_face.ravel()] = number[-1, -1]
            face[1:-1, 1:-1] = (np.arange(new.shape[1]).reshape(ni - 1, nj - 1)
                                + first_face)
            self.faces = np.concatenate([self.faces, new], axis=1)
        lines, sides = [], []
        if faces < 4:
            # along the first index, one row of points after the other
            seen = (shown[:-1] & shown[1:]).T.ravel()
            lines.append(np.array([number[:-1].T.ravel(),
                                   number[1:].T.ravel()])[:, seen])
            sides.append(np.array([face[1:-1, 1:].T.ravel(),
                                   face[1:-1, :-1].T.ravel()])[:, seen])
        if faces < 2 or faces in (4, 5):
            seen = (shown[:, :-1] & shown[:, 1:]).ravel()
            lines.append(np.array([number[:, :-1].ravel(),
                                   number[:, 1:].ravel()])[:, seen])
            sides.append(np.array([face[1:, 1:-1].ravel(),
                                   face[:-1, 1:-1].ravel()])[:, seen])
        if not shown.all():
            # the points left out in the middle height, to keep the size
            z = points[2]
            good = z[shown.ravel()]
            with np.errstate(all="ignore"):
                total = np.add.accumulate(good)[-1] if len(good) else ZERO
                z[~shown.ravel()] = total / F(len(good))
        self.points = np.concatenate([self.points, points], axis=1)
        empty = np.zeros((2, 0), dtype=np.int64)
        self.surfaces.append(Surface(
            pen, spots, np.concatenate(lines or [empty], axis=1),
            np.concatenate(sides or [empty], axis=1)))

    def box(self, extent, values, names, upright, kind, colour):
        """GR3AXS: the box around extent (x, y, z; lowest, mean, highest)
        with values (x, y, z; at both ends) along its edges."""
        pen, spots = _style(colour)
        first = self.points.shape[1]
        corners = []
        for j in (0, 2):
            for k in (0, 2):
                for m in (0, 2):
                    corners.append([
                        extent[i][e] + (extent[i][2] - extent[i][0])
                        * F(0.001) * F(e - 1)
                        for i, e in enumerate((j, k, m))])
        self.points = np.concatenate(
            [self.points, np.array(corners, dtype=F).T], axis=1)
        lines = np.array(BOX, dtype=np.int64).T + first
        self.surfaces.append(Surface(pen, spots, lines,
                                     np.full((2, 12), -1, dtype=np.int64)))
        values = [(low, low if extent[i][1] == extent[i][0] else high)
                  for i, (low, high) in enumerate(values)]
        if self.axes is None:
            self.axes = (len(self.surfaces) - 1,)
        self.axes = self.axes[:1] + (values, names, upright,
                                     max(abs(kind) - 1, 0) % 6 + 1)

    def rotate(self, turns):
        """GR3ROT: turn about fixed axes, one after the other."""
        one, two, three = (_rotation(axis, angle) for axis, angle in turns)
        turn = _product(three, _product(two, one))
        x, y, z = self.points
        self.points = np.array([r[0] * x + r[1] * y + r[2] * z
                                for r in turn], dtype=F)


def _rotation(axis, angle):
    a = float(F(math.atan(1.0)) / F(45) * angle)
    s, c = F(math.sin(a)), F(math.cos(a))
    if axis == "Z":
        return (c, -s, ZERO), (s, c, ZERO), (ZERO, ZERO, ONE)
    if axis == "Y":
        return (c, ZERO, s), (ZERO, ONE, ZERO), (-s, ZERO, c)
    return (ONE, ZERO, ZERO), (ZERO, c, -s), (ZERO, s, c)


def _product(a, b):
    return tuple(tuple(r[0] * b[0][k] + r[1] * b[1][k] + r[2] * b[2][k]
                       for k in range(3)) for r in a)


def plot(gr, space):
    """GR3PLO: draw the surfaces as large as they fit between the corners
    set by GRSCLC."""
    x, y = space.points[:2]
    extent = x.min(), y.min(), x.max(), y.max()
    margin_x = F(.01) * (extent[2] - extent[0])
    margin_y = F(.01) * (extent[3] - extent[1])
    xmin, ymin = extent[0] - margin_x, extent[1] - margin_y
    xmax, ymax = extent[2] + margin_x, extent[3] + margin_y
    cm, values = list(gr.cm), list(gr.values)
    height, angle, font = gr.char_height, gr.char_angle, gr.gks.font
    x0, y0, x1, y1 = cm
    if (ymax - ymin) * (x1 - x0) > (xmax - xmin) * (y1 - y0):
        size = (xmax - xmin) * (y1 - y0) / (ymax - ymin)
        x0 = (x1 + x0 - size) * F(0.5)
        x1 = x0 + size
    else:
        size = (ymax - ymin) * (x1 - x0) / (xmax - xmin)
        y0 = (y1 + y0 - size) * F(0.5)
        y1 = y0 + size
    gr.grsclc(x0, y0, x1, y1)
    gr.grsclv(xmin, ymin, xmax, ymax)
    spots = [s.spots for s in space.surfaces]
    if space.axes:
        _axes(gr, space)
    dash = list(gr.dash)
    gr.grdsh(ONE, ZERO, ONE)
    if space.faces.shape[1]:
        _hidden(gr, space, extent)
    else:
        _all(gr, space, extent)
    for surface, n in zip(space.surfaces, spots):
        surface.spots = n
    gr.grdsh(*dash)
    gr.gks.align = (0, 4)
    gr.grchrc(height, angle)
    gr.grfont(font)
    gr.grsclc(*cm)
    gr.grsclv(*values)


# axes --------------------------------------------------------------------
def _axes(gr, space):
    """Values along the edges of the box that are farthest from its middle.
    """
    which, values, names, upright, kind = space.axes
    box = space.surfaces[which]
    gr.grnwpn(box.pen)
    gr.grspts(box.spots)
    seen = box.spots > 0
    if kind % 2:
        box.spots = 0
    if kind > 4:
        print("GR3PLO: logarithmic axes are not available, the values are "
              "left out.")
    x, y = space.points[:2]
    a, b = box.lines
    middle = []
    for v in (x, y):
        total = ZERO
        for k in range(4):
            total = total + v[a[k]]
            total = total + v[b[k]]
        middle.append(total * F(.125))
    mx, my = middle
    edge = []
    for i in range(3):
        farthest, best = ZERO, 0
        for k in range(4 * i, 4 * i + 4):
            away = min(np.sqrt((x[p] - mx) * (x[p] - mx)
                               + (y[p] - my) * (y[p] - my))
                       for p in (a[k], b[k]))
            if away >= farthest * F(1.000004):
                farthest, best = away, k
        edge.append(best)
    fx = (gr.values[2] - gr.values[0]) / (gr.cm[2] - gr.cm[0])
    fy = (gr.values[3] - gr.values[1]) / (gr.cm[3] - gr.cm[1])
    gks, size = gr.gks, gr.char_height
    for i in range(3):
        p, q = a[edge[i]], b[edge[i]]
        low, high = values[i]
        if kind % 2 and seen:
            gr.grjmp(x[p], y[p])
            gr.grdrw(x[q], y[q])
        dx, dy = x[q] - x[p], y[q] - y[p]
        if not (dx >= 0 or upright):
            p, q, dx, dy, low, high = q, p, -dx, -dy, high, low
        if dx == 0 and dy == 0:
            continue
        length = np.sqrt(dx * dx + dy * dy)
        dx, dy = dx / length, dy / length
        left = dx * (my - y[p]) - dy * (mx - x[p]) <= 0
        sx, sy = (dx, dy) if left else (F(-3) * dx, F(-3) * dy)
        if kind > 2 and low != high:
            logarithmic = i == 2 and kind > 4
            if not logarithmic:
                straight_axis(gr, x[p], y[p], x[q], y[q], low, high, left)
            if left:
                far = F(11 if logarithmic else 9)
                sx, sy = sx + dx * far, sy + dy * far
            else:
                far = F(9 if logarithmic else 7)
                sx, sy = sx - dx * far, sy - dy * far
        name = names[i].rstrip(" ")[:20] or " "
        gks.gschup(-dy, dx)
        gks.gschh(size * fx)
        gks.gschxp(min(length / (F(len(name)) * size * fx), F(1.2)))
        space_ = F(len(name)) * size
        tx = F(.5) * (x[p] + x[q] - (space_ * dx + size * sy * F(1.25)) * fx)
        ty = F(.5) * (y[p] + y[q] - (space_ * dy - size * sx * F(1.25)) * fy)
        if seen:
            gks.text(tx, ty, name)
        gks.gschxp(ONE)


def straight_axis(gr, x1, y1, x2, y2, low, high, left):
    """GRAXLIN: ticks and numbers from low to high along a line that is
    there already; left: on its left side."""
    gks, size, cm, v = gr.gks, gr.char_height, gr.cm, gr.values
    if low > high:
        x1, y1, x2, y2, low, high, left = (x2, y2, x1, y1, high, low,
                                           not left)
    fx = (cm[2] - cm[0]) / (v[2] - v[0])
    fy = (cm[3] - cm[1]) / (v[3] - v[1])
    rise, run = (y2 - y1) * fy, (x2 - x1) * fx
    length = np.sqrt(rise * rise + run * run)
    parts = length / (F(5) * size)
    if parts < F(0.5):
        return
    most = _nearest(parts)
    extent = abs(high - low)
    top = high + extent * F(1e-5)
    bottom = low - extent * F(1e-5)
    digits = max(whole_part(float(_log(abs(t) * F(1.000001))) + 1000.0)
                 - 1000 for t in (top, bottom))
    exponent = (0 if -1 <= digits <= 3
                else digits + 1 if digits < -1 else digits - 3)
    factor = F(10.0 ** -exponent)
    top, bottom = top * factor, bottom * factor
    before = max(0, digits + 1 - exponent)
    if digits < 0:
        before = max(0, before - 1)
    if low < 0:
        before += 1
    x1, y1 = cm[0] + (x1 - v[0]) * fx, cm[1] + (y1 - v[1]) * fy
    x2, y2 = cm[0] + (x2 - v[0]) * fx, cm[1] + (y2 - v[1]) * fy
    height, expansion, align = gks.height, gks.expansion, gks.align
    gks.gschh(size)
    gks.gschxp(ONE)
    if rise < 0:
        gks.align = (1 if left else 3, 4)
        gks.gschup(-run, -rise)
    else:
        gks.align = (3 if left else 1, 4)
        gks.gschup(run, rise)
    window = gks.window[1]
    gks.gswn(1, ZERO, XMAXCM, ZERO, YMAXCM)
    steps = _steps(top, bottom, most, digits - exponent)
    if steps is None:
        # both values the same to the last digit: GR does not end here
        gks.gswn(1, *window)
        gks.gschxp(expansion)
        gks.gschh(height)
        gks.align = align
        return
    step, count, more, hop, first, last = steps
    limit = F(hop / 10.0)
    after = (max(0, 1000 - whole_part(F(float(_log(step))
                                        + 1000.00000001))) + more)
    cx, cy = (x2 - x1) / (top - bottom), (y2 - y1) / (top - bottom)
    width = min(before + after + 1, 9)
    dx = rise / length * size * F(0.2)
    dy = -run / length * size * F(0.2)
    if left:
        dx, dy = -dx, -dy
    dx2, dy2 = F(2) * dx, F(2) * dy
    labels = []

    def tick(p, ax, ay):
        sx = F(float(x1) + (p - float(bottom)) * float(cx))
        sy = F(float(y1) + (p - float(bottom)) * float(cy))
        ex, ey = sx + ax, sy + ay
        gks.gpl([sx, ex], [sy, ey])
        return ex, ey

    ticks = whole_part((float(last) + float(last - first) * 1e-5
                        - float(first)) / hop)
    for k in range(ticks + 1):
        p = float(first) + hop * k
        tick(p, dx, dy)
        n = whole_part((p + float(limit)) / float(step) + 10000.0)
        if F(abs(float(F(n - 10000) * step) - p)) < limit:
            ex, ey = tick(p, dx2, dy2)
            gks.text(ex + dx, ey + dy, fixed(p, width, after))
            labels.append(F(p))
    if exponent:
        first_two = (labels + [first, first][len(labels):])[:2]
        at = (first_two[0] + first_two[1]) / F(2)
        dx3, dy3 = F(2.5) * dx2, F(2.5) * dy2
        far = F(4) if length / F(count) < 1 else ONE
        x = x1 + (at - bottom) * cx + dx3 * far
        y = y1 + (at - bottom) * cy + dy3 * far
        gks.text(x, y, "*10  ")
        if left == bool(rise >= 0):
            x, y = x + dy3, y - dx3
        else:
            x, y = x - dy3, y + dx3
        gks.gschh(size * F(.625))
        gks.text(x, y, "     " + whole(exponent, 3))
    gks.gswn(1, *window)
    gks.gschxp(expansion)
    gks.gschh(height)
    gks.align = align


def _steps(top, bottom, most, power):
    """The step of the numbers of an axis, how many steps fit, the digits
    it needs more, the step of the ticks, the first and the last tick;
    None if there is no step."""
    def ends(hop):
        return (F((whole_part(float(bottom) / hop + 1000.0) - 999) * hop),
                F((whole_part(float(top) / hop + 1000.0) - 1000) * hop))

    while True:
        power -= 1
        hop = 10.0 ** power
        first, last = ends(hop)
        if _nearest(abs(float(last - first) / hop)) > most:
            break
        if hop <= float(top - bottom) * 1e-6 or power < -30:
            return None
    step = F(hop * 10.0)
    if abs((last - first) / step) > most:
        step = step * F(10)
    count = _nearest((last - first) / step)
    more = 0
    for k, divisor in enumerate((5, 2, 5, 2)):
        if count * divisor <= most:
            step = step / F(divisor)
            count = count * divisor or _nearest((last - first) / step)
            more = int(k == 3)
    hop = float(step) / 10.0
    first, last = ends(hop)
    return step, count, more, hop, first, last


def _nearest(v):
    v = float(v)
    return whole_part(v + 0.5 if v >= 0 else v - 0.5)


def _log(v):
    return F(math.log10(v)) if v > 0 else F(-math.inf)


# lines -------------------------------------------------------------------
def _all(gr, space, extent):
    """All lines, those that go on from the last one in one piece."""
    x, y = space.points[:2]
    near = max(extent[2] - extent[0], extent[3] - extent[1]) * F(0.0001)
    surfaces, before = space.surfaces, gr.spots
    gr.grnwpn(surfaces[0].pen)
    seen = surfaces[0].spots > 0
    start = next((s.lines[0][0] for s in surfaces if s.lines.shape[1]), None)
    if start is None:
        return
    px, py, ex, ey = [], [], x[start], y[start]
    for k, surface in enumerate(surfaces):
        gr.grspts(surface.spots)
        new = k > 0
        for a, b in surface.lines.T:
            sx, sy = x[a], y[a]
            px.append(ex)
            py.append(ey)
            if (abs(ex - sx) >= near or abs(ey - sy) >= near
                    or len(px) == 500 or new):
                if len(px) > 1 and seen:
                    gr.polyline(px, py)
                if new:
                    gr.grnwpn(surface.pen)
                    new, seen = False, surface.spots > 0
                px, py = [sx], [sy]
            ex, ey = x[b], y[b]
    if seen:
        gr.polyline(px + [ex], py + [ey])
    gr.grspts(before)


def _hidden(gr, space, extent):
    """The lines of all surfaces where no face is in front of them."""
    with np.errstate(all="ignore"):
        faces = Faces(space, extent)
        before = gr.spots
        v = gr.values
        for surface in space.surfaces:
            if surface.spots <= 0:
                continue
            gr.grspts(surface.spots)
            gr.grnwpn(surface.pen)
            least = F(0.002 if surface.spots > 15 else 0.000002)
            least = least * least * ((v[2] - v[0]) * (v[2] - v[0])
                                     + (v[3] - v[1]) * (v[3] - v[1]))
            last = surface is space.surfaces[-1]
            for k in range(0, surface.lines.shape[1], CHUNK):
                part = slice(k, k + CHUNK)
                _draw(gr, space, faces, surface.lines[:, part],
                      surface.sides[:, part], least,
                      last and k + CHUNK >= surface.lines.shape[1])
        gr.grspts(before)


def _draw(gr, space, faces, lines, sides, least, last):
    x, y, z = space.points
    line = [v[i] for i in lines for v in (x, y, z)]
    number, start, end = faces.cover(line, sides, last)
    number, start, end = _open_pieces(lines.shape[1], number, start, end)
    ax, ay, _, bx, by, _ = (v[number] for v in line)
    x1 = (ONE - start) * ax + start * bx
    y1 = (ONE - start) * ay + start * by
    x2 = (ONE - end) * ax + end * bx
    y2 = (ONE - end) * ay + end * by
    long = (x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1) > least
    n = np.count_nonzero(long)
    if n:
        pen = np.tile(np.array([0, 1], dtype=np.int32), n)
        gr.pen_moves(pen, np.array([x1[long], x2[long]]).T.ravel(),
                     np.array([y1[long], y2[long]]).T.ravel())


def _open_pieces(n, number, start, end):
    """What the covered parts start to end leave of the lines 0 to n - 1,
    from 0 to 1 each, in order."""
    order = np.lexsort((start, number))
    number, start, end = number[order], start[order], end[order]
    out = []
    plain = np.ones(n, dtype=bool)
    plain[number] = False
    at, reach = -1, 1.0
    for i, a, b in zip(number.tolist(), start.tolist(), end.tolist()):
        if i != at:
            if reach < 1.0:
                out.append((at, reach, 1.0))
            at, reach = i, 0.0
        if a > reach:
            out.append((i, reach, a))
        if b > reach:
            reach = b
    if reach < 1.0:
        out.append((at, reach, 1.0))
    i, a, b = (np.array(c) for c in zip(*out)) if out else ((), (), ())
    i = np.concatenate([np.array(i, dtype=np.int64), np.flatnonzero(plain)])
    a = np.concatenate([np.array(a, dtype=F), np.zeros(plain.sum(), F)])
    b = np.concatenate([np.array(b, dtype=F), np.ones(plain.sum(), F)])
    order = np.lexsort((a, i))
    return i[order], a[order], b[order]


class Faces:
    """The faces of all surfaces, each of two triangles, and the cells of a
    raster over the picture they touch."""

    def __init__(self, space, extent):
        x, y, z = space.points
        self.extent = extent
        self.corner = space.faces
        self.qx = [x[i] for i in space.faces]
        self.qy = [y[i] for i in space.faces]
        qz = [z[i] for i in space.faces]
        self.xmin, self.xmax = np.min(self.qx, 0), np.max(self.qx, 0)
        self.ymin, self.ymax = np.min(self.qy, 0), np.max(self.qy, 0)
        self.zmax = np.max(qz, 0)
        self._normals(qz)
        self._raster(space.room)

    def _normals(self, qz):
        """Planes of both triangles: n1 x + n2 y + n3 z = n4, n3 >= 0."""
        (x1, x2, x3, x4), (y1, y2, y3, y4), (z1, z2, z3, z4) = (
            self.qx, self.qy, qz)
        ax, ay, az = x4 - x2, y4 - y2, z4 - z2
        self.planes, third = [], []
        for bx, by, bz in ((x2 - x1, y2 - y1, z2 - z1),
                           (x3 - x2, y3 - y2, z3 - z2)):
            n1 = by * az - ay * bz
            n2 = bx * az - ax * bz
            n3 = bx * ay - ax * by
            third.append(n3)
            down = n3 < 0
            n1 = np.where(down, -n1, n1)
            n2 = np.where(down, n2, -n2)
            n3 = np.where(down, -n3, n3)
            self.planes.append((n1, n2, n3, n1 * x2 + n2 * y2 + n3 * z2))
        self.twisted = third[0] * third[1] < 0

    def _raster(self, room):
        """Faces of each cell (cell, by columns of the list start)."""
        count = self.corner.shape[1]
        ex = self.extent
        nr = whole_part(max(np.sqrt(F(count) * F(0.5)), ONE))
        while True:
            xdiv = F(nr) / (ex[2] - ex[0])
            ydiv = F(nr) / (ex[3] - ex[1])
            xl = _cut((self.xmin - ex[0]) * xdiv + ONE)
            xh = np.minimum(nr, _cut((self.xmax - ex[0]) * xdiv + ONE))
            yl = _cut((self.ymin - ex[1]) * ydiv + ONE)
            yh = np.minimum(nr, _cut((self.ymax - ex[1]) * ydiv + ONE))
            xl, yl = np.maximum(xl, 1), np.maximum(yl, 1)
            nx, ny = np.maximum(xh - xl + 1, 0), np.maximum(yh - yl + 1, 0)
            before = np.cumsum(nx * ny) - nx * ny
            full = np.flatnonzero(before > 4 * room - nr * nr)
            if not len(full):
                break
            nr = whole_part(F(.75) * F(nr)
                            * np.sqrt(F(int(full[0])) / F(room)))
            nr = max(nr, 1)
        self.nr = nr
        face = np.repeat(np.arange(count), nx * ny)
        k = np.arange(len(face)) - np.repeat(before, nx * ny)
        ny = ny[face]
        cell = nr * (yl[face] + k % ny - 1) + xl[face] + k // ny
        order = np.argsort(cell, kind="stable")
        self.member = face[order]
        self.start = np.searchsorted(cell[order], np.arange(nr * nr + 2))

    def _cells(self, ax, ay, bx, by):
        """The cells of the raster each line goes through."""
        nr, ex = self.nr, self.extent
        xdiv, ydiv = F(nr) / (ex[2] - ex[0]), F(nr) / (ex[3] - ex[1])
        swap = ~(ax < bx)
        ax, bx = np.where(swap, bx, ax), np.where(swap, ax, bx)
        ay, by = np.where(swap, by, ay), np.where(swap, ay, by)
        x0, x1 = (ax - ex[0]) * xdiv, (bx - ex[0]) * xdiv
        y0, y1 = (ay - ex[1]) * ydiv, (by - ex[1]) * ydiv
        up = y0 <= y1
        first = _cut(x0) + 1
        cut = _cut(x1)
        broken = cut.astype(F) < x1
        last = np.minimum(np.where(broken, cut, cut - 1), nr - 1)
        steps = np.maximum(last - first + 1, 0)
        # one column of cells after the other, the last one at the end
        line = np.repeat(np.arange(len(ax)), steps + 1)
        begin = np.cumsum(steps + 1) - steps - 1
        k = np.arange(len(line)) - begin[line]
        end = k == steps[line]
        column = np.where(end, (cut + broken)[line], first[line] + k)
        t = (column.astype(F) - x0[line]) / (x1 - x0)[line]
        new = (ONE - t) * y0[line] + t * y1[line]
        new = np.where(end, y1[line], new)
        old = np.where(k == 0, y0[line], np.roll(new, 1))
        old = _cut(np.minimum(old + ONE, F(nr)))
        new = _cut(np.minimum(new + ONE, F(nr)))
        low, high = np.where(up[line], old, new), np.where(up[line], new, old)
        rows = np.maximum(high - low + 1, 0)
        at = np.repeat(np.arange(len(line)), rows)
        j = np.arange(len(at)) - (np.cumsum(rows) - rows)[at]
        cell = nr * (low[at] + j - 1) + column[at]
        line = line[at]
        inside = (cell > 0) & (cell <= nr * nr)
        line, cell = line[inside], cell[inside]
        return line, cell

    def _pairs(self, lines):
        """The lines and the faces that may hide them: with a cell of the
        raster in common and neither beside nor behind each other."""
        ax, ay, az, bx, by, bz = lines
        line, cell = self._cells(ax, ay, bx, by)
        size = self.start[cell + 1] - self.start[cell]
        total = np.cumsum(size)
        low = [np.minimum(a, b) for a, b in ((ax, bx), (ay, by), (az, bz))]
        high = [np.maximum(a, b) for a, b in ((ax, bx), (ay, by))]
        count, found, begin = self.corner.shape[1], [], 0
        while begin < len(cell):
            done = total[begin - 1] if begin else 0
            end = max(np.searchsorted(total, done + BLOCK, "right"),
                      begin + 1)
            n = size[begin:end]
            at = np.repeat(np.arange(begin, end), n)
            j = np.arange(len(at)) - np.repeat(np.cumsum(n) - n, n)
            face, of = self.member[self.start[cell[at]] + j], line[at]
            keep = ((low[2][of] < self.zmax[face])
                    & (high[0][of] >= self.xmin[face])
                    & (low[0][of] <= self.xmax[face])
                    & (high[1][of] >= self.ymin[face])
                    & (low[1][of] <= self.ymax[face]))
            found.append(of[keep] * count + face[keep])
            begin = end
        key = np.sort(np.concatenate(found)) if found else np.zeros(0, int)
        key = key[np.diff(key, prepend=-1) != 0]
        return key // count, key % count

    def cover(self, lines, sides, last):
        """Parts of the lines that are behind a face: the numbers of the
        lines, start and end of each part."""
        line, face = self._pairs(lines)
        # the faces on both sides of a line do not hide it
        one, two = sides[0][line] == face, sides[1][line] == face
        upper = ~(one | two)
        lower = upper.copy()
        if last:
            # only the very last line is looked at once more
            end = line == sides.shape[1] - 1
            lower |= end & one & self.twisted[face]
            upper |= end & two & self.twisted[face]
        keep = upper | lower
        line, face, upper, lower = (v[keep] for v in (line, face, upper,
                                                      lower))
        ax, ay, az, bx, by, bz = (v[line] for v in lines)
        qx, qy = [v[face] for v in self.qx], [v[face] for v in self.qy]
        dx, dy = bx - ax, by - ay
        side = [(v - ay) * dx - (u - ax) * dy for u, v in zip(qx, qy)]
        sign = [(s > 0).astype(np.int8) - (s < 0) for s in side]

        def crossing(i, j):
            det = side[j] - side[i]
            t = ((qx[j] - ax) * (qy[j] - qy[i])
                 - (qy[j] - ay) * (qx[j] - qx[i]))
            return t / det

        t13 = crossing(1, 3)
        out = []
        for triangle, wanted, plane in (((0, 1, 3), upper, self.planes[0]),
                                        ((3, 1, 2), lower, self.planes[1])):
            a, b, c = triangle
            signs = np.array([sign[a], sign[b], sign[c]])
            wanted = wanted & (signs.max(0) > 0) & (signs.min(0) < 0)
            if triangle[0] == 0:
                # edges 1-2, 1-4, 2-4
                cut = [sign[0] != sign[1], sign[0] != sign[3],
                       sign[1] != sign[3]]
                size = [abs(side[0] - side[1]), abs(side[0] - side[3]),
                        abs(side[1] - side[3])]
                at = [crossing(0, 1), crossing(0, 3), t13]
            else:
                # edges 2-4, 3-4, 2-3
                cut = [sign[1] != sign[3], sign[2] != sign[3],
                       sign[1] != sign[2]]
                size = [abs(side[1] - side[3]), abs(side[3] - side[2]),
                        abs(side[1] - side[2])]
                at = [t13, crossing(2, 3), crossing(1, 2)]
            # of three edges that are cut the shortest one is left out
            every = cut[0] & cut[1] & cut[2]
            big = size[0] > size[1]
            third = np.where(big, size[1] > size[2], size[0] > size[2])
            cut[2] = cut[2] & ~(every & third)
            cut[1] = cut[1] & ~(every & ~third & big)
            cut[0] = cut[0] & ~(every & ~third & ~big)
            low, high = np.ones(len(line), F), np.zeros(len(line), F)
            for c, t in zip(cut, at):
                low = np.where(c, np.fmin(low, t), low)
                high = np.where(c, np.fmax(high, t), high)
            low, high = np.fmax(low, ZERO), np.fmin(high, ONE)
            t = (high + low) * F(.5)
            zm = (ONE - t) * az + t * bz
            xm = (ONE - t) * ax + t * bx
            ym = (ONE - t) * ay + t * by
            n1, n2, n3, n4 = (v[face] for v in plane)
            hides = (wanted & (high > low + F(.0001))
                     & (n3 * zm < n4 - n1 * xm - n2 * ym))
            out.append((line[hides], low[hides], high[hides]))
        return tuple(np.concatenate(v) for v in zip(*out))


def _cut(v):
    """Whole part of 32 bit reals."""
    v = np.where(np.abs(v) < 1e9, v, 0)
    return v.astype(np.int64)
