"""The drawing layer under GR: transformations, clipping, line types, text
strokes, markers and filled areas, down to the pen positions of the page
(600 per inch).

All values are 32 bit reals combined in a fixed order, so that a position is
rounded to the same point of the page as by the GLI GKS library.
"""

import math
import sys

import numpy as np

from . import glyphs
from .colours import COLOURS
from .page import Page

F = np.float32
ZERO, ONE, HALF = F(0), F(1), F(0.5)
EPS = F(1.0e-6)

# page size in m and in pen positions of the PostScript output
PAGE_M = (F(0.28575), F(0.19685))
PAGE_DOTS = (6749.0, 4649.0)

LEFT, RIGHT, BOTTOM, TOP = 1, 2, 4, 8
HOLLOW, SOLID, HATCH = 0, 1, 3

# marker numbers of GR (-101 to -114) as marker types
GR_MARKERS = dict(zip(range(-114, -100), (
    -20, -15, -18, -5, -17, -3, -7, -1, -16, -19, -14, -12, -2, -6)))

ERRORS = {51: "Rectangle definition is invalid",
          52: "Viewport is not within the NDC unit square",
          62: "Linetype is invalid",
          65: "Colour index is invalid",
          66: "Marker type is invalid",
          70: "Text font is invalid",
          72: "Character expansion factor is invalid",
          73: "Character height is invalid",
          74: "Character up vector is invalid",
          78: "Style index is invalid",
          100: "Number of points is invalid"}


def nint(v):
    """Nearest pen position: the integer part of v + 0.5. Values without a
    position (NaN) go far off the page."""
    v = np.asarray(v, dtype=np.float64) + 0.5
    far = ~(np.abs(v) < 2147483648.0)
    return np.where(far, -2147483648.0, np.where(far, 0.0, v)).astype(np.int64)


def outcode(x, y, box):
    """Sides of the clip box (left, right, bottom, top) the points are
    outside of."""
    xl, xr, yb, yt = box
    return (np.where(x < xl, LEFT, np.where(x > xr, RIGHT, 0))
            + np.where(y < yb, BOTTOM, np.where(y > yt, TOP, 0)))


def clip_lines(x1, y1, x2, y2, box):
    """Lines cut at the clip box: new end points and which are visible."""
    x1, y1, x2, y2 = (a.copy() for a in (x1, y1, x2, y2))
    xl, xr, yb, yt = box
    s1, s2 = outcode(x1, y1, box), outcode(x2, y2, box)
    visible = np.ones(len(x1), dtype=bool)
    active = np.ones(len(x1), dtype=bool)
    for _ in range(4):
        active &= (s1 != 0) | (s2 != 0)
        visible[active] = (s1 & s2)[active] == 0
        active &= visible
        k = np.flatnonzero(active)
        if not len(k):
            break
        first = s1[k] != 0
        s = np.where(first, s1[k], s2[k])
        ax, ay, bx, by = x1[k], y1[k], x2[k], y2[k]
        left, right = (s & LEFT) != 0, (s & RIGHT) != 0
        bottom = (s & BOTTOM) != 0
        side = left | right
        xs = np.where(left, xl, xr)
        ys = np.where(bottom, yb, yt)
        x = np.where(side, xs, ax + (bx - ax) * (ys - ay) / (by - ay))
        y = np.where(side, ay + (by - ay) * (xs - ax) / (bx - ax), ys)
        code = outcode(x, y, box)
        one, two = k[first], k[~first]
        x1[one], y1[one], s1[one] = x[first], y[first], code[first]
        x2[two], y2[two], s2[two] = x[~first], y[~first], code[~first]
    return x1, y1, x2, y2, visible


class Gks:
    """State of the drawing layer and the pages drawn so far."""

    def __init__(self):
        self.pages = []
        self.page = None
        self.window = {t: (ZERO, ONE, ZERO, ONE) for t in (0, 1, 2)}
        self.viewport = dict(self.window)
        self.norm = {}
        for t in self.window:
            self._set_norm(t)
        self.tnr = 0
        self.matrix = ((ONE, ZERO, ZERO), (ZERO, ONE, ZERO))
        self.identity = True
        self.ltype, self.lwidth = 1, ONE
        self.line_colour = self.marker_colour = self.fill_colour = 1
        self.text_colour = 1
        self.marker, self.marker_size = 1, ONE
        self.font = 1
        self.height, self.up = F(0.01), (ZERO, ONE)
        self.expansion = ONE
        self.align = (0, 0)
        self.style, self.hatch = HOLLOW, 1
        # of the page: kept from one page to the next
        self.current = None
        self.marker_angle = ZERO
        self.ws_window = (ZERO, ONE, ZERO, ONE)
        self.ws_viewport = (ZERO, PAGE_M[1], ZERO, PAGE_M[1])
        self._set_device()

    # state ---------------------------------------------------------------
    @staticmethod
    def error(number, routine):
        print("GKS error %d: %s in routine %s"
              % (number, ERRORS[number], routine), file=sys.stderr)

    def _set_norm(self, t):
        w, v = self.window[t], self.viewport[t]
        a = (v[1] - v[0]) / (w[1] - w[0])
        c = (v[3] - v[2]) / (w[3] - w[2])
        self.norm[t] = (a, v[0] - w[0] * a, c, v[2] - w[2] * c)

    def _set_device(self):
        """Factors from the unit square to the pen positions of the page."""
        w, v = self.ws_window, self.ws_viewport
        f = F(PAGE_DOTS[0] / 0.28575)
        h = F(PAGE_DOTS[1] / 0.19685)
        e = (v[1] - v[0]) / (w[1] - w[0])
        g = (v[3] - v[2]) / (w[3] - w[2])
        self.device = (e * f, f * (v[0] - w[0] * e),
                       g * h, h * (v[2] - w[2] * g))
        self.page_size = (self.device[0] * (w[1] - w[0]),
                          self.device[2] * (w[3] - w[2]))

    def set_workstation(self, xcm, ycm):
        """The picture of xcm by ycm as large as fits on the page."""
        rx, ry = PAGE_M
        if rx > xcm and ry > ycm:
            rx, ry = xcm, ycm
        else:
            xratio, yratio = xcm / rx, ycm / ry
            ratio = yratio if yratio > xratio else xratio
            rx, ry = xcm / ratio, ycm / ratio
        aspect = ycm / xcm
        self.ws_viewport = (ZERO, rx, ZERO, ry)
        self.ws_window = ((ZERO, ONE, ZERO, aspect) if aspect < 1
                          else (ZERO, ONE / aspect, ZERO, ONE))
        self._set_device()

    def gswn(self, t, xmin, xmax, ymin, ymax):
        if xmin >= xmax or ymin >= ymax:
            self.error(51, "GSWN")
            return
        self.window[t] = (xmin, xmax, ymin, ymax)
        self._set_norm(t)

    def gsvp(self, t, xmin, xmax, ymin, ymax):
        if xmin >= xmax or ymin >= ymax:
            self.error(51, "GSVP")
            return
        if xmin < 0 or xmax > 1 or ymin < 0 or ymax > 1:
            self.error(52, "GSVP")
            return
        self.viewport[t] = (xmin, xmax, ymin, ymax)
        self._set_norm(t)

    def gselnt(self, t):
        self.tnr = t

    def set_font(self, font):
        if font == 0:
            self.error(70, "GSTXFP")
            return
        if abs(font) > 2:
            print("GR font %d is not available, font 1 is used." % font,
                  file=sys.stderr)
        self.font = font

    def gschh(self, height):
        if height <= 0:
            self.error(73, "GSCHH")
        else:
            self.height = height

    def gschxp(self, factor):
        if factor <= 0:
            self.error(72, "GSCHXP")
        else:
            self.expansion = factor

    def gschup(self, ux, uy):
        if abs(ux) <= EPS and abs(uy) <= EPS:
            self.error(74, "GSCHUP")
        else:
            self.up = (ux, uy)

    def gsln(self, ltype):
        self.ltype = ltype

    def gsmk(self, marker):
        marker = GR_MARKERS.get(marker, marker)
        if marker < -20 or marker == 0 or marker > 5:
            self.error(66, "GSMK")
        else:
            self.marker = marker

    def colour(self, index):
        """Colour of lines, markers, texts and filled areas."""
        if index < 0:
            for name in ("GSTXCI", "GSPLCI", "GSPMCI", "GSFACI"):
                self.error(65, name)
            return
        self.line_colour = self.marker_colour = index
        self.fill_colour = self.text_colour = index

    def gsfasi(self, index):
        index = {-106: 7, -105: 7, -104: 1, -103: 8, -102: 8, -101: 2,
                 -6: 4, -5: 10, -4: 3, -3: 9, -2: 2, -1: 1}.get(index, index)
        if index < 0:
            self.error(78, "GSFASI")
        else:
            self.hatch = index

    def rotate(self, angle):
        """Turn all that follows by angle about the middle of the unit
        square."""
        c, s = F(math.cos(float(angle))), F(math.sin(float(angle)))
        x = y = HALF
        t11, t12, t21, t22 = ONE * c, ONE * s, -ONE * s, ONE * c
        t13 = x + ZERO - x * t11 - y * t21
        t23 = y + ZERO - x * t12 - y * t22
        self.matrix = ((t11, t12, t13), (t21, t22, t23))
        self.identity = (t11, t12, t13, t21, t22, t23) == (1, 0, 0, 0, 1, 0)

    # transformations -----------------------------------------------------
    def to_ndc(self, x, y, t):
        if t > 0:
            a, b, c, d = self.norm[t]
            x, y = a * x + b, c * y + d
        return x, y

    def from_ndc(self, x, y, t):
        a, b, c, d = self.norm[t]
        return (x - b) / a, (y - d) / c

    def segment(self, x, y):
        if self.identity:
            return x, y
        (a, b, c), (d, e, f) = self.matrix
        return x * a + y * d + c, x * b + y * e + f

    def clip_box(self):
        w, v = self.ws_window, self.viewport[self.tnr]
        xl, xr = max(v[0], w[0]), min(v[1], w[1])
        yb, yt = max(v[2], w[2]), min(v[3], w[3])
        xl, yb = self.segment(xl, yb)
        xr, yt = self.segment(xr, yt)
        if xl > xr:
            xl, xr = xr, xl
        if yb > yt:
            yb, yt = yt, yb
        return xl, xr, yb, yt

    def to_dots(self, x, y):
        a, b, c, d = self.device
        return nint(a * x + b), nint(c * y + d)

    # output --------------------------------------------------------------
    def _open_page(self):
        if self.page is None:
            self.page = Page(self.page_size)
            self.pages.append(self.page)
            self.current = 1
        return self.page

    def new_page(self):
        self.page = None

    def _rgb(self, index):
        """Colour of an index; the one in use for indices without any."""
        if index < len(COLOURS):
            self.current = index
        return COLOURS[self.current]

    def _strokes(self, x, y, start, width, ltype, colour):
        """Lines through the points x, y of the unit square, one line from
        each index of start to the next."""
        x, y = self.segment(x, y)
        box = self.clip_box()
        n = len(x)
        begin = np.zeros(n, dtype=bool)
        begin[start] = True
        seg = np.flatnonzero(~begin)         # end points of the pieces
        if not len(seg):
            return
        x1, y1, x2, y2, vis = clip_lines(x[seg - 1], y[seg - 1],
                                         x[seg], y[seg], box)
        cut = (~vis | (np.abs(x2 - x[seg]) > EPS)
               | (np.abs(y2 - y[seg]) > EPS))
        # the pen moves where a line begins and after a piece cut or not seen
        up = np.empty(len(seg), dtype=bool)
        up[0] = True
        up[1:] = cut[:-1]
        up |= begin[seg - 1]
        x1, y1, x2, y2, up = (a[vis] for a in (x1, y1, x2, y2, up))
        if not len(x2):
            return
        at = np.cumsum(1 + up) - 1           # place of the end points
        px = np.empty(at[-1] + 1, dtype=F)
        py = np.empty_like(px)
        move = np.zeros(len(px), dtype=bool)
        px[at], py[at] = x2, y2
        px[at[up] - 1], py[at[up] - 1] = x1[up], y1[up]
        move[at[up] - 1] = True
        ix, iy = self.to_dots(px, py)
        keep = move.copy()
        keep[1:] |= move[:-1] | (ix[1:] != ix[:-1]) | (iy[1:] != iy[:-1])
        self.page.lines(ix[keep], iy[keep], np.flatnonzero(move[keep]),
                        width, ltype, colour)

    def polylines(self, x, y, start):
        """GPL for each line of x, y (start: index of its first point)."""
        page = self._open_page()
        colour = self._rgb(self.line_colour)
        x, y = self.to_ndc(x, y, self.tnr)
        with np.errstate(all="ignore"):
            self._strokes(x, y, start, abs(self.lwidth), self.ltype, colour)
        page.empty = False

    def gpl(self, x, y):
        if len(x) < 2:
            self.error(100, "GPL")
            return
        self.polylines(np.asarray(x, dtype=F), np.asarray(y, dtype=F), [0])

    def gpm(self, x, y):
        page = self._open_page()
        size = self.marker_size
        rx, ry = ZERO, ONE
        if not self.identity:
            (a, b, _), (d, e, _) = self.matrix
            rx, ry = rx * a + ry * d, rx * b + ry * e
        angle = F(-math.atan2(float(rx), float(ry)) * 180.0 / math.pi)
        if abs(angle - self.marker_angle) > EPS:
            self.marker_angle = abs(angle)
            page.marker_angle = self.marker_angle
        colour = self._rgb(self.marker_colour)
        xl, xr, yb, yt = self.clip_box()
        x, y = self.to_ndc(np.asarray(x, dtype=F), np.asarray(y, dtype=F),
                           self.tnr)
        x, y = self.segment(x, y)
        inside = (xl <= x) & (x <= xr) & (yb <= y) & (y <= yt)
        ix, iy = self.to_dots(x[inside], y[inside])
        page.markers(ix, iy, self.marker, abs(size), page.marker_angle,
                     abs(F(size * F(1.5))), colour)
        page.empty = False

    # text ----------------------------------------------------------------
    def _character_base(self):
        """Vectors of the width and of the height of the characters."""
        ux, uy = self.up
        scale = np.sqrt(ux * ux + uy * uy)
        ux, uy = ux / scale, uy / scale
        a, _, c, _ = self.norm[self.tnr] if self.tnr > 0 else (ONE, 0, ONE, 0)
        hx, hy = a * (ux * self.height), c * (uy * self.height)
        bx, by = a * (uy * self.height), c * (-ux * self.height)
        return (bx * self.expansion, by * self.expansion, hx, hy)

    def _text_start(self, x, y, chars, base):
        x, y = self.to_ndc(x, y, self.tnr)
        width = sum(c.width for c in chars)
        size, bottom, low, cap, top = chars[-1].cell
        horizontal, vertical = self.align
        ax = ay = ZERO
        if horizontal > 1:
            ax = {2: -HALF, 3: -ONE}[horizontal] * F(width)
        if vertical == 1:
            ay = F(low - top)
        elif vertical == 2:
            ay = F(low - cap)
        elif vertical == 3:
            ay = F(-(cap - low)) * HALF
        elif vertical == 5:
            ay = F(low - bottom)
        dx, dy = _along(base, ax, ay, size)
        return x, y, x + dx, y + dy, ay, size

    def text(self, x, y, string):
        """GTX and GQTXX: draw the text and return where it ends."""
        page = self._open_page()
        page.empty = False
        colour = self._rgb(self.text_colour)
        string = string[:254].replace("\xa0", " ")
        chars = [character(self.font, c) for c in string]
        if not chars:
            return x, y
        with np.errstate(all="ignore"):
            base = self._character_base()
            x0, y0, xn, yn, ay, size = self._text_start(x, y, chars, base)
            px, py, start, n = [], [], [], 0
            visible = string.find("\0")
            for i, char in enumerate(chars):
                if len(char.x) and (visible < 0 or i < visible):
                    dx, dy = _along(base, char.x, char.y, char.cell[0])
                    px.append(xn + dx)
                    py.append(yn + dy)
                    start.extend(char.start + n)
                    n += len(dx)
                dx, dy = _along(base, F(char.width), ZERO, char.cell[0])
                xn, yn = xn + dx, yn + dy
            if n:
                self._strokes(np.concatenate(px), np.concatenate(py), start,
                              ONE, 1, colour)
            qx = x0 if self.align[0] == 2 else xn
            dx, dy = _along(base, ZERO, -ay, size)
            return self.from_ndc(qx + dx, yn + dy, self.tnr)

    # filled areas --------------------------------------------------------
    def gfa(self, x, y):
        if len(x) < 3:
            self.error(100, "GFA")
            return
        page = self._open_page()
        colour = self._rgb(self.fill_colour)
        x, y = np.asarray(x, dtype=F), np.asarray(y, dtype=F)
        with np.errstate(all="ignore"):
            if self.style == SOLID:
                ix, iy = self._outline(x, y)
                page.area(ix, iy, colour)
            elif self.style == HATCH:
                self._hatch(x, y, colour)
            else:
                ix, iy = self._outline(x, y)
                page.lines(ix, iy, [0], ONE, 1, colour)
        page.empty = False

    def _outline(self, x, y):
        """Closed outline, its points moved onto the clip box."""
        x, y = self.to_ndc(x, y, self.tnr)
        x, y = self.segment(x, y)
        box = self.clip_box()
        xl, xr, yb, yt = box
        xo, yo = np.roll(x, 1), np.roll(y, 1)
        x1, y1, x2, y2, vis = clip_lines(xo, yo, x, y, box)
        limit = (lambda a: np.fmin(np.fmax(a, xl), xr),
                 lambda a: np.fmin(np.fmax(a, yb), yt))
        x1, x2 = limit[0](x1), limit[0](x2)
        y1, y2 = limit[1](y1), limit[1](y2)
        cut = ~vis | (np.abs(x2 - x) > EPS) | (np.abs(y2 - y) > EPS)
        px, py = [], []
        corner = True
        for i in range(len(x)):
            if corner:
                px.append(x1[i])
                py.append(y1[i])
            px.append(x2[i])
            py.append(y2[i])
            corner = cut[i]
        ix, iy = self.to_dots(np.array(px, dtype=F), np.array(py, dtype=F))
        keep = np.ones(len(ix), dtype=bool)
        keep[2:] = (ix[2:] != ix[1:-1]) | (iy[2:] != iy[1:-1])
        return ix[keep], iy[keep]

    def _hatch(self, x, y, colour):
        t = self.tnr
        xmin, ymin = self.to_ndc(x.min(), y.min(), t)
        xmax, ymax = self.to_ndc(x.max(), y.max(), t)
        x, y = self.to_ndc(x, y, t)
        kind = int(math.fmod(self.hatch - 1, 6)) + 1
        step = F(0.02) if self.hatch > 6 else F(0.01)
        d = max(xmax - xmin, ymax - ymin)
        slant = step * np.sqrt(F(2))
        sets = []
        if kind in (1, 5):
            sets.append((xmin, step, ZERO, ymin, ZERO, ymax - ymin))
        if kind in (2, 5):
            sets.append((xmin, ZERO, xmax - xmin, ymin, step, ZERO))
        if kind in (3, 6):
            sets.append((xmin, ZERO, d, ymin - d, slant, d))
        if kind in (4, 6):
            sets.append((xmax, ZERO, -d, ymin - d, slant, d))
        for s in sets:
            self._hatch_lines(x, y, s, xmax, ymax, colour)

    def _hatch_lines(self, x, y, lines, xend, yend, colour):
        x0, xinc, dx, y0, yinc, dy = lines
        epsx = abs((xend - x0) * F(1e-5))
        epsy = abs((yend - y0) * F(1e-5))
        x3, y3 = np.roll(x, 1), np.roll(y, 1)
        number = 0
        while True:
            number += 1
            x1, y1 = x0 + F(number) * xinc, y0 + F(number) * yinc
            if not (x1 <= xend and y1 <= yend):
                return
            points = []
            for i in range(len(x)):
                p = _intersection(x1, y1, x1 + dx, y1 + dy,
                                  x3[i], y3[i], x[i], y[i])
                if (p is not None
                        and min(x3[i], x[i]) - epsx <= p[0]
                        <= max(x3[i], x[i]) + epsx
                        and min(y3[i], y[i]) - epsy <= p[1]
                        <= max(y3[i], y[i]) + epsy):
                    points.append(p)
            _exchange_sort(points, 0 if abs(xinc) <= EPS else 1, number % 2)
            for a, b in zip(points[0::2], points[1::2]):
                self._strokes(np.array([a[0], b[0]], dtype=F),
                              np.array([a[1], b[1]], dtype=F), [0],
                              ONE, 1, colour)


def _along(base, x, y, size):
    """The point x, y of a character cell in the directions of the text."""
    bx, by, ux, uy = base
    xrel, yrel = x / F(size), y / F(size)
    return bx * xrel + ux * yrel, by * xrel + uy * yrel


def _intersection(x1, y1, x2, y2, x3, y3, x4, y4):
    """Where the straight lines 1-2 and 3-4 meet, None if parallel."""
    upright1, upright2 = abs(x1 - x2) <= EPS, abs(x3 - x4) <= EPS
    a1 = None if upright1 else (y2 - y1) / (x2 - x1)
    a2 = None if upright2 else (y4 - y3) / (x4 - x3)
    if upright1 and upright2:
        return None
    if upright1:
        return x1, y3 + a2 * (x1 - x3)
    if upright2:
        return x3, y1 + a1 * (x3 - x1)
    if not abs(a1 - a2) > EPS:
        return None
    x = (y1 - y3 - a1 * x1 + a2 * x3) / (a2 - a1)
    return x, y1 + a1 * (x - x1)


def _exchange_sort(points, key, descending):
    for i in range(len(points) - 1):
        for j in range(i, len(points)):
            if (points[j][key] > points[i][key] if descending
                    else points[j][key] < points[i][key]):
                points[i], points[j] = points[j], points[i]


class Character:
    """One character: width, cell and strokes (points relative to the left
    edge and the base line, index of the first point of each stroke)."""

    def __init__(self, code, cell, dots="", width=None):
        left, right = ord(code[0]) - 82, ord(code[1]) - 82
        self.cell = cell
        self.width = right - left if width is None else width
        strokes = (code[2:] + " " + dots).split()
        x, y, self.start = [], [], []
        for stroke in strokes:
            self.start.append(len(x))
            x += [ord(c) - 82 - left for c in stroke[0::2]]
            y += [ord(c) - 82 - cell[2] for c in stroke[1::2]]
        self.x, self.y = np.array(x, dtype=F), np.array(y, dtype=F)
        self.start = np.array(self.start, dtype=int)


_CHARACTERS = {}
_LATIN = {196: "A", 214: "O", 220: "U", 228: "a", 246: "o", 252: "u"}
_OTHER = {171: "<", 187: ">", 183: ".", 169: "@"}


def character(font, char):
    """Character of a GR font; German letters as GR draws them, other
    characters above 126 blank."""
    key = (font, char)
    if key not in _CHARACTERS:
        _CHARACTERS[key] = _character(*key)
    return _CHARACTERS[key]


def _character(font, char):
    duplex = abs(font) == 2
    table = glyphs.DUPLEX if duplex else glyphs.SIMPLEX
    code = ord(char)
    if char == "_":
        return Character(glyphs.UNDERSCORE, glyphs.UNDERSCORE_CELL)
    if code == 223:
        return Character(glyphs.SHARP_S, glyphs.CELL)
    dots = ""
    if code in _LATIN:
        char = _LATIN[code]
        dots = (glyphs.DUPLEX_DOTS if duplex else glyphs.SIMPLEX_DOTS)[char]
    char = _OTHER.get(code, char)
    number = ord(char) - 32
    if number == 0:
        return Character(table[0], glyphs.CELL, width=glyphs.CELL[0] // 2)
    if not 0 < number < 95:
        return Character(table[0], glyphs.CELL, width=glyphs.CELL[0])
    return Character(table[number], glyphs.CELL, dots)
