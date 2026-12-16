"""The GR calls of Eirene and Triang: scales in cm and in values, pens,
line types, texts, markers and filled areas, drawn through gks.py.

Like gks.py with 32 bit reals in a fixed order of operations.
"""

import math

import numpy as np

from . import gr3
from .axes import graxs
from .gks import F, ONE, ZERO, Gks, HATCH, HOLLOW, SOLID
from .page import XMAXCM, YMAXCM

YDC = YMAXCM / XMAXCM
DEGREE = F(6.2831853072) / F(360)
MAXPKT = 300

# GR font numbers as font numbers of the drawing layer
FONTS = (-1, -2, -3, -4, -4, -13, -14, -14, -5, -6, -6, -7, -8, -51, -10, -9,
         -11, -51, -1, -51)
GERMAN = {"A": 196, "O": 214, "U": 220, "a": 228, "o": 246, "u": 252,
          "s": 223}

# symbols of the marker numbers from 100 on, in units of the marker size
_SQ = 0.3535534
_OCT = ((.218508, .135045), (.353553, .353553), (.135045, .218508))
SYMBOLS = (
    ((.4330127, -.25), (0., .5), (-.4330127, -.25)),
    ((_SQ, _SQ), (-_SQ, _SQ), (-_SQ, -_SQ), (_SQ, -_SQ)),
    ((.5, .0), (.25, .4330127), (-.25, .4330127), (-.5, .0),
     (-.25, -.4330127), (.25, -.4330127)),
    ((-0.500000, 0.000000), (-0.482963, -0.129411), (-0.433012, -0.250001),
     (-0.353553, -0.353554), (-0.249999, -0.433013), (-0.129409, -0.482963),
     (0.000001, -0.500000), (0.129410, -0.482963), (0.250000, -0.433013),
     (0.353554, -0.353553), (0.433013, -0.250000), (0.482963, -0.129410),
     (0.500000, 0.000000), (0.482963, 0.129410), (0.433013, 0.250000),
     (0.353554, 0.353553), (0.250000, 0.433013), (0.129410, 0.482963),
     (0.000001, 0.500000), (-0.129409, 0.482963), (-0.249999, 0.433013),
     (-0.353553, 0.353554), (-0.433012, 0.250001), (-0.482963, 0.129411)),
    ((.47, .16), (.16, .16), (.16, .47), (-.16, .47), (-.16, .16),
     (-.47, .16), (-.47, -.16), (-.16, -.16), (-.16, -.47), (.16, -.47),
     (.16, -.16), (.47, -.16)),
    ((0.080000, -0.500000), (0.080000, -0.069282), (0.473013, 0.180718),
     (0.393013, 0.319282), (0.000000, 0.092376), (-0.393013, 0.319282),
     (-0.473013, 0.180718), (-0.080000, -0.046188), (-0.080000, -0.500000)),
    ((.5, 0.), (.25, .433013), (.1, .173205), (-.1, .173205),
     (-.25, .433013), (-.5, 0.), (-.2, 0.), (-.1, -.173205),
     (-.25, -.433013), (.25, -.433013), (.1, -.173205), (.2, 0.)),
    _OCT + tuple((-x, y) for x, y in _OCT[::-1])
    + tuple((-x, -y) for x, y in _OCT) + tuple((x, -y) for x, y in _OCT[::-1]),
    ((0., .5), (.112257, .154508), (.475528, .154508), (.181636, -.059017),
     (.293893, -.404508), (0., -.190983), (-.293893, -.404508),
     (-.181636, -.059017), (-.475528, .154508), (-.112257, .154508)),
    ((0., .5), (.293893, -.404508), (-.475528, .154508), (.475528, .154508),
     (-.293893, -.404508)))


class Gr:
    """The state of GR and the pages drawn (gks.pages)."""

    def __init__(self):
        self.gks = Gks()
        self.gks.set_workstation(XMAXCM, YMAXCM)
        self.cm = [ZERO, ZERO, XMAXCM, YMAXCM]
        self.values = list(self.cm)
        self.dash = [ONE, ZERO, ONE]
        self.char_height, self.char_angle = F(0.3), ZERO
        self.colour = 1
        self.spots = 16
        self.symbol_size = F(0.2)
        self.rotated = False
        self.marker = 999
        self.xunits = self.yunits = ONE
        self.text_end = (ZERO, ZERO)
        self.lx, self.ly = [], []            # points of the open line
        self.mx, self.my = [], []            # waiting markers
        self.gks.gsvp(1, ZERO, ONE, ZERO, YDC)
        self.gks.gswn(1, ZERO, XMAXCM, ZERO, YMAXCM)
        self.gks.gselnt(1)
        self.grchrc(self.char_height, self.char_angle)
        self.grnwpn(1)

    # lines ---------------------------------------------------------------
    def flush_line(self):
        if len(self.lx) > 1:
            self.gks.gpl(self.lx, self.ly)
            self.lx, self.ly = [], []

    def flush_markers(self):
        if self.mx:
            self.gks.gpm(self.mx, self.my)
            self.mx, self.my = [], []

    def flush(self):
        self.flush_line()
        self.flush_markers()

    def grjmp(self, x, y):
        self.flush()
        self.lx, self.ly = [x], [y]

    def grdrw(self, x, y):
        if len(self.lx) == MAXPKT:
            self.gks.gpl(self.lx, self.ly)
            self.lx, self.ly = self.lx[-1:], self.ly[-1:]
        self.flush_markers()
        self.lx.append(x)
        self.ly.append(y)

    def pen_moves(self, pen, x, y):
        """A run of GRJMP (pen 0) and GRDRW (pen 1) calls at once."""
        if not len(pen):
            return
        if pen[0]:
            self.flush_markers()
        else:
            self.flush()
            self.lx, self.ly = [], []
        x = np.concatenate([np.asarray(self.lx, dtype=F), x])
        y = np.concatenate([np.asarray(self.ly, dtype=F), y])
        jump = np.concatenate([np.ones(len(self.lx), dtype=np.int32), pen])
        jump[0] = 0
        begin = np.flatnonzero(jump == 0)
        length = np.diff(np.append(begin, len(x)))
        # the last line stays open, long ones are drawn in pieces that share
        # a point
        last = begin[-1]
        take, start, n = [], [], 0
        for b, size in zip(begin, length):
            while size > MAXPKT:
                take.append((b, b + MAXPKT))
                b, size = b + MAXPKT - 1, size - MAXPKT + 1
            if b < last and size > 1:
                take.append((b, b + size))
        self.lx, self.ly = list(x[b:]), list(y[b:])
        if not take:
            return
        for b, e in take:
            start.append(n)
            n += e - b
        at = np.concatenate([np.arange(b, e) for b, e in take])
        self.gks.polylines(x[at], y[at], start)

    def polyline(self, x, y):
        """GRLN: the points x, y in pieces of at most 300."""
        self.flush()
        for i in range(0, len(x) - 1, MAXPKT - 1):
            self.gks.gpl(x[i:i + MAXPKT], y[i:i + MAXPKT])

    def grdsh(self, a1, a2, a3):
        self.dash = [a1, a2, a3]
        self.flush()
        if a2 < F(0.0035):
            ltype = 1
        elif a3 < a1:
            ltype = 4
        elif abs(a1 - a3) < F(0.1e-2) and a1 < a2:
            ltype = 3
        else:
            ltype = 2
        self.gks.gsln(ltype)

    def grspts(self, spots):
        self.flush()
        width = 1 if spots <= 18 else min((spots - 15) // 2, 8)
        self.gks.lwidth = F(width)
        self.spots = spots

    def grnwpn(self, pen):
        self.flush()
        self.gks.colour(1 if pen == 8 else pen)
        self.colour = pen

    # scales --------------------------------------------------------------
    def _scale(self):
        cm, v = self.cm, self.values
        with np.errstate(all="ignore"):
            self.xunits = (v[2] - v[0]) / (cm[2] - cm[0])
            self.yunits = (v[3] - v[1]) / (cm[3] - cm[1])
            xl = v[0] - cm[0] * self.xunits
            yl = v[1] - cm[1] * self.yunits
            xr = v[2] + (XMAXCM - cm[2]) * self.xunits
            yr = v[3] + (YMAXCM - cm[3]) * self.yunits
        self.gks.gswn(1, xl, xr, yl, yr)
        self.grchrc(self.char_height, self.char_angle)

    def grsclc(self, xmin, ymin, xmax, ymax):
        self.gks.gsvp(1, ZERO, ONE, ZERO, F(0.7266))
        self.cm = [xmin, ymin, xmax, ymax]
        self.flush()
        self._scale()

    def grsclv(self, xmin, ymin, xmax, ymax):
        self.values = [xmin, ymin, xmax, ymax]
        self.flush()
        self._scale()

    def grclp(self, clip):
        self.flush()
        gks = self.gks
        if clip == 0:
            gks.gselnt(1)
            return
        cm, v = list(self.cm), list(self.values)
        if self.rotated:
            x1, x2 = XMAXCM - cm[3], XMAXCM - cm[1]
            y1, y2 = cm[0], cm[2]
            sx = (v[2] - v[0]) / (cm[2] - cm[0])
            sy = (v[3] - v[1]) / (cm[3] - cm[1])
            turned = (v[0] + sx * (x1 - cm[0]), v[1] + sy * (y1 - cm[1]),
                      v[0] + sx * (x2 - cm[0]), v[1] + sy * (y2 - cm[1]))
            self.grsclc(x1, y1, x2, y2)
            self.grsclv(*turned)
        view = gks.viewport[1]
        fx = (view[1] - view[0]) / XMAXCM
        fy = (view[3] - view[2]) / YMAXCM
        gks.gsvp(2, max(ZERO, self.cm[0] * fx), min(ONE, self.cm[2] * fx),
                 max(ZERO, self.cm[1] * fy), min(ONE, self.cm[3] * fy))
        v = self.values
        gks.gswn(2, v[0], v[2], v[1], v[3])
        gks.gselnt(2)
        if self.rotated:
            self.grsclc(*self.cm)
            self.grsclv(*self.values)

    def graxs(self, option, text_x, text_y):
        graxs(self, option, text_x, text_y)

    def gr90dg(self):
        self.rotated = True
        self.gks.rotate(F(3.141592) * F(0.5))

    # texts ---------------------------------------------------------------
    def grfont(self, font):
        self.gks.set_font(FONTS[font - 1] if 0 < font <= 20 else font)

    def grchrc(self, height, angle):
        self.char_height = height
        angle = F(math.fmod(float(angle) + 360e6, 360.0))
        with np.errstate(all="ignore"):
            if 45 < angle < 135 or 225 < angle < 315:
                size, width = height * self.xunits, self.yunits / self.xunits
            else:
                size, width = height * self.yunits, self.xunits / self.yunits
        self.gks.gschh(size)
        self.gks.gschxp(width)
        self.char_angle = angle
        s, c = _sincos(angle)
        self.gks.gschup(-s, c)

    def _in_cm(self, draw, window, restore):
        """Draw a text in a window in cm, so that it is not distorted."""
        gks = self.gks
        t = gks.tnr
        height, up, expansion = gks.height, gks.up, gks.expansion
        gks.gswn(t, *window)
        gks.gschh(self.char_height)
        s, c = _sincos(self.char_angle)
        gks.gschup(-s, c)
        gks.gschxp(ONE)
        end = draw()
        gks.gswn(t, *restore)
        gks.gschh(height)
        gks.gschxp(expansion)
        gks.gschup(*up)
        return end

    def _right_angle(self):
        angle = int(self.char_angle + F(0.5))
        return angle // 90 * 90 == angle

    def grtxt(self, x, y, text):
        """GRTXT with the text already cut to its length."""
        if not text:
            return
        self.flush()
        gks, cm, v = self.gks, self.cm, self.values
        with np.errstate(all="ignore"):
            ratio = self.xunits / self.yunits
            text = escapes(text)
            if abs(ratio - ONE) <= F(0.1) or (
                    self._right_angle() and F(1e-5) < ratio < F(1e5)):
                self.text_end = gks.text(x, y, text)
                return
            window = ((ZERO, XMAXCM, ZERO, YMAXCM) if gks.tnr == 1
                      else (cm[0], cm[2], cm[1], cm[3]))
            xc = cm[0] + (x - v[0]) / self.xunits
            yc = cm[1] + (y - v[1]) / self.yunits
            xe, ye = self._in_cm(lambda: gks.text(xc, yc, text), window,
                                 gks.window[gks.tnr])
            self.text_end = (v[0] + (xe - cm[0]) * self.xunits,
                             v[1] + (ye - cm[1]) * self.yunits)

    def grtxtc(self, text):
        """GRTXTC: a text that goes on where the last one ended."""
        if not text:
            return
        self.flush()
        gks = self.gks
        x, y = self.text_end
        with np.errstate(all="ignore"):
            ratio = self.xunits / self.yunits
            text = escapes(text)
            if (abs(ratio - ONE) <= F(0.1) and self._right_angle()
                    and not ratio < F(0.5e-5) and not ratio > F(0.5e5)):
                self.text_end = gks.text(x, y, text)
                return
            w = gks.window[gks.tnr]
            window = (w[0] / self.xunits, w[1] / self.xunits,
                      w[2] / self.yunits, w[3] / self.yunits)
            xc, yc = x / self.xunits, y / self.yunits
            xe, ye = self._in_cm(lambda: gks.text(xc, yc, text), window, w)
            self.text_end = (xe * self.xunits, ye * self.yunits)

    # markers, arrows and filled areas ------------------------------------
    def grmrks(self, height):
        self.flush()
        self.symbol_size = height
        self.gks.marker_size = height / F(0.2)

    def grjmps(self, x, y, number):
        self.flush_line()
        if len(self.mx) == MAXPKT:
            self._points(number if number >= 100 else None)
        if number >= 100:
            self._symbol(x, y, number)
            return
        number = _marker(number)
        if number != self.marker:
            self.flush_markers()
            self.marker = number
            self.gks.gsmk(number)
        self.mx.append(x)
        self.my.append(y)

    def _points(self, number):
        """The waiting markers, 300 of them."""
        self.flush_markers()

    def _symbol(self, x, y, number):
        """A symbol drawn (200, 400, ...) or filled (100, 300, ...)."""
        dash = list(self.dash)
        self.grdsh(ONE, ZERO, ONE)
        gks, cm, v = self.gks, self.cm, self.values
        window = gks.window[gks.tnr]
        if gks.tnr == 1:
            gks.gswn(1, ZERO, XMAXCM, ZERO, YMAXCM)
        else:
            gks.gswn(gks.tnr, cm[0], cm[2], cm[1], cm[3])
        # numbers without a symbol give the first one
        shape = number % 100 if number % 100 < len(SYMBOLS) else 0
        with np.errstate(all="ignore"):
            u = cm[0] + (x - v[0]) / self.xunits
            w = cm[1] + (y - v[1]) / self.yunits
            points = np.array(SYMBOLS[shape], dtype=F)
            px = u + points[:, 0] * self.symbol_size
            py = w + points[:, 1] * self.symbol_size
        if (number - 100) // 100 % 2 == 1:
            self.grfill(px, py, 1, 0)
        else:
            gks.gpl(np.append(px, px[0]), np.append(py, py[0]))
        gks.gswn(gks.tnr, *window)
        self.grdsh(*dash)

    def grarrw(self, xa, ya, xe, ye, length, width, closed):
        """An arrow from xa, ya to xe, ye with a head of length by width
        cm."""
        cm, v, xu, yu = self.cm, self.values, self.xunits, self.yunits
        with np.errstate(all="ignore"):
            x1, y1 = cm[0] + (xa - v[0]) / xu, cm[1] + (ya - v[1]) / yu
            x2, y2 = cm[0] + (xe - v[0]) / xu, cm[1] + (ye - v[1]) / yu
            size = np.sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1))
            if size == 0:
                return
            length, width = abs(length), abs(width)
            self.grjmp(xa, ya)
            self.grdrw(xe, ye)
            ex, ey = (x2 - x1) / size, (y2 - y1) / size
            nx, ny = -ey, ex
            if size < length:
                xm, ym = x1, y1
                width = width * (size / length)
            else:
                xm = x1 + (size - length) * ex
                ym = y1 + (size - length) * ey
            half = F(0.5) * width
            px, py = xm - half * nx, ym - half * ny
            qx, qy = xm + half * nx, ym + half * ny
            px, py = v[0] + (px - cm[0]) * xu, v[1] + (py - cm[1]) * yu
            qx, qy = v[0] + (qx - cm[0]) * xu, v[1] + (qy - cm[1]) * yu
        self.grjmp(px, py)
        self.grdrw(xe, ye)
        self.grdrw(qx, qy)
        if closed:
            self.grdrw(px, py)

    def grfill(self, x, y, style, kind):
        self.flush()
        if style == 2:
            print("GRFILL: patterns are not available.")
            style = 0
        elif not 0 <= style <= 3:
            print("GRFILL: wrong style, possible are 0, 1 and 3.")
            style = 0
        self.gks.style = {0: HOLLOW, 1: SOLID, 3: HATCH}[style]
        if style == 3:
            self.gks.gsfasi(kind)
        self.gks.gfa(x, y)
        self.gks.style = HOLLOW

    # surfaces in space ---------------------------------------------------
    def gr3dim(self, workspace):
        self.space = gr3.Space(workspace)

    def gr3net(self, x, y, z, faces, colour):
        self.space.net(x, y, z, faces, colour)

    def gr3axs(self, extent, values, names, upright, kind, colour):
        self.space.box(extent, values, names, upright, kind, colour)

    def gr3rot(self, turns):
        self.space.rotate(turns)

    def gr3plo(self, how):
        if how[:3] != "HID" or "," in how:
            print("GR3PLO: %s is not available, HID is used." % how)
        gr3.plot(self, self.space)

    # pages ---------------------------------------------------------------
    def grnxtf(self):
        self.flush()
        if self.rotated:
            self.gr90dg()
        self.gks.new_page()

    def grend(self):
        self.flush()


def _sincos(angle):
    a = float(angle * DEGREE)
    return F(math.sin(a)), F(math.cos(a))


def _marker(number):
    if number > 5:
        number = -((number - 5) % 14) - 100
        if number == -100:
            number = -114
    return number


def escapes(text):
    """The escapes of GR texts: backslash, @ or ^ before a letter give a
    German letter, before anything else nothing."""
    out, escape = [], False
    for c in text:
        if escape:
            if c in GERMAN:
                out.append(chr(GERMAN[c]))
            escape = False
        elif c in "\\@^":
            escape = True
        else:
            out.append(c)
    return "".join(out)
