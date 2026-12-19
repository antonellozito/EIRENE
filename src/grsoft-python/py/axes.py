"""GRAXS: axes with ticks, numbers and texts around the picture."""

import math

import numpy as np

from .gks import F, ONE, ZERO
from .numbers import fixed, mantissa, whole

PI = F(3.1415926536)
SPACE = F(1) - F(1) / F(1.7320508076)    # gap after a character, in heights
NONE = -32766
DIGITS = (3, 2)                          # before and after the point
SMALL_TICKS = {1: 4, 2: 3, 5: 4}         # between two numbers, by their step


def power(n):
    """10.**n of 32 bit reals."""
    base, out, k = F(10), ONE, abs(n)
    if k % 2:
        out = base
    while k > 1:
        k //= 2
        base = base * base
        if k % 2:
            out = out * base
    return ONE / out if n < 0 else out


def wrap(n):
    """A whole number of 32 bits."""
    return (int(n) + 2**31) % 2**32 - 2**31


def whole_part(v):
    """The integer part as Fortran takes it."""
    v = float(v)
    if not abs(v) < 2**31:
        return -2**31
    return int(v)


def options(text):
    """The axes asked for: for x and y 0 none, 1 at the lower edge, 2 at the
    upper edge, 3 both; negative with grid lines. Other options of GRAXS
    are reported and left out."""
    axes = [0, 0]
    for word in text.split(","):
        name, _, value = word.partition("=")
        name = name.strip()
        if not name:
            continue
        try:
            which = {"X": 0, "XACHSE": 0, "Y": 1, "YACHSE": 1}[name]
            value = int(value) if value.strip() else 1
            if not 1 <= abs(value) <= 3:
                raise ValueError
            axes[which] = value
        except (KeyError, ValueError):
            print("GRAXS: option %s is not available." % word.strip())
    return axes


def ticks(a, b, length, height, angle, least):
    """Numbers along an axis from a to b, length cm long: the first one and
    the step as multiples of 10**n, n, and the digits before and after the
    point (0, 0 for an axis without numbers)."""
    low, high = (b, a) if a > b else (a, b)
    extent = high - low
    step = extent / F(150)
    h = F(math.log10(step)) if step > 0 else F(-math.inf if step == 0
                                               else math.nan)
    n = whole_part(h) if h >= 0 else whole_part(h + F(79)) - 79
    unit = power(n)
    h = step / unit
    if h >= 5:
        first, unit, n = 0, unit * F(10), n + 1
    elif h >= 2:
        first = 2
    else:
        first = 1
    found = None
    for _ in range(4):
        for factor in (1, 2, 5)[first:]:
            step = F(factor) * unit
            if step > extent:
                return found[:3] + ((0, 0),) if found else None
            space = length / extent * step
            start, digits, size = _numbers(high, low, factor, n)
            found = (start, factor, n)
            if digits is not None:
                need = ((abs(_cos(angle)) * F(size) + abs(_sin(angle)))
                        * height + least)
                if need <= space:
                    return start, factor, n, digits
        first, unit, n = 0, unit * F(10), n + 1
    return found + (digits or (0, 0),)


def _sin(a):
    return F(math.sin(float(a)))


def _cos(a):
    return F(math.cos(float(a)))


def _numbers(high, low, factor, n):
    """First number at or above low as a multiple of 10**n, digits before
    and after the point of the numbers up to high (None: too many) and
    their width in characters."""
    logs, widths, negative, start = [0, 0], [0, 0], [False, False], 0
    for j, (x, up) in enumerate(((high, False), (low, True))):
        if x == 0:
            start, widths[j] = 0, NONE
            continue
        if x < 0:
            negative[j], x, up = True, -x, not up
        digits, e = mantissa(x)
        digits = digits * 10 // factor
        e = e - 1 - n
        if e <= -7:
            count = 1 if up else 0
            if count:
                logs[j] = n
                start, widths[j] = factor, negative[j] + n
            else:
                start, widths[j] = 0, NONE
            continue
        if e < 0:
            count = digits // 10**-e
            if up and digits - count * 10**-e:
                count += 1
            start = count * factor
            if not start:
                widths[j] = NONE
                continue
            logs[j] = int(math.log10(start) + 1e-8) + n
        else:
            start = digits * factor
            logs[j] = int(math.log10(start) + 1e-8) + e + n
            start = wrap(start * wrap(10**e))
        widths[j] = negative[j] + logs[j]
    if negative[1]:
        start = -start
    if widths[0] >= widths[1]:
        if widths[0] == NONE:
            return start, (1, 0), 1
        top, size = logs[0] + 1, int(negative[0])
    else:
        top, size = logs[1] + 1, int(negative[1])
    before, after = DIGITS
    if top <= before and -n <= after:
        if n >= 0:
            return start, (top, 0), size + top
        return start, (max(top, 0), -n), size + max(top, 0) - n + 1
    if top - n <= before + after:
        return start, (top - n, NONE), top - n
    return start, None, 0


class _Axis:
    """One axis: GR calls with the coordinate along the axis first."""

    def __init__(self, gr, along_x):
        self.gr = gr
        self.along_x = along_x

    def line(self, u1, v1, u2, v2):
        if self.along_x:
            self.gr.grjmp(u1, v1)
            self.gr.grdrw(u2, v2)
        else:
            self.gr.grjmp(v1, u1)
            self.gr.grdrw(v2, u2)

    def text(self, u, v, text):
        if self.along_x:
            self.gr.grtxt(u, v, text)
        else:
            self.gr.grtxt(v, u, text)


def graxs(gr, option, text_x, text_y):
    axes = options(option)
    height, angle = gr.char_height, gr.char_angle
    least = F(2) * height
    dash = list(gr.dash)
    gr.grdsh(ONE, ZERO, ONE)
    cm, v = gr.cm, gr.values
    ends = ((v[0], v[2]), (v[1], v[3]))
    with np.errstate(all="ignore"):
        length = (abs(cm[2] - cm[0]), abs(cm[3] - cm[1]))
        per_cm = [abs(e[1] - e[0]) / s for e, s in zip(ends, length)]
        radians = PI / F(180) * angle
        for i in (0, 1):
            if axes[i]:
                _axis(gr, i, axes, ends, length[i],
                      (per_cm[i], per_cm[1 - i]), height, radians, least,
                      angle - F(90) if i else angle, (text_x, text_y)[i],
                      dash)
            radians = radians - PI / F(2)
    gr.grdsh(*dash)


def _axis(gr, i, axes, ends, length, per_cm, height, radians, least, angle,
          text, dash):
    found = ticks(ends[i][0], ends[i][1], length, height, radians, least)
    if found is None:
        return
    start, factor, n, digits = found
    unit = power(n)
    first, step = F(start) * unit, F(factor) * unit
    small = SMALL_TICKS[factor]
    grid = axes[i] < 0
    place = axes[i] = abs(axes[i])
    other = axes[1 - i]
    edges = (abs(other) == 2 or other == 0, abs(other) <= 1)
    tick = height * per_cm[1]
    axis = _Axis(gr, i == 0)
    u, w = ends[i], ends[1 - i]
    if place != 3:
        _ticks(axis, u, (w[place - 1], w[2 - place]), edges, grid, first,
               step, small, tick, per_cm[0], dash)
    else:
        _ticks(axis, u, w, edges, grid, first, step, small, tick, per_cm[0],
               dash)
        _ticks(axis, u, w[::-1], edges, False, first, step, small, tick,
               per_cm[0], dash)
    side = place
    if i:
        # seen along the y axis the sides are the other way round
        w = w[::-1]
        side = 3 - place if place != 3 else 3
    _labels(gr, axis, u, w, per_cm, height, side, digits, angle, first, step,
            n, text)


def _ticks(axis, u, w, edges, grid, first, step, small, tick, per_cm, dash):
    """The line of an axis at w[0] from u[0] to u[1] and its ticks, away
    from w[1]."""
    eps, tolerance = F(2.0e-4) * per_cm, F(0.04) * per_cm
    v = w[0]
    axis.line(u[0], v, u[1], v)
    if v > w[1]:
        tick = -tick
    long, short = v - tick, v - tick / F(2)
    low, high = (u[1], u[0]) if u[0] > u[1] else (u[0], u[1])
    edges = edges[::-1] if u[0] > u[1] else edges
    small_step = step / F(small + 1)
    x = ZERO
    if first >= low + tolerance:
        count = whole_part((first - (low - eps)) / small_step)
        x = first - F(count) * small_step
        at = first
    elif edges[0]:
        count, at = 0, first
    else:
        axis.line(first, v, first, long)
        count, x, at = small, first + small_step, first + step
    for _ in range(whole_part((high - tolerance - at) / step) + 1):
        for _ in range(count):
            axis.line(x, v, x, short)
            x = x + small_step
        count, x = small, at + small_step
        if grid and at != low:
            axis.gr.grdsh(*dash)
            axis.line(at, w[1], at, v)
            axis.gr.grdsh(ONE, ZERO, ONE)
        axis.line(at, v, at, long)
        at = at + step
    last = at <= high + eps
    if not last:
        small = whole_part(((high + eps) - (at - step)) / small_step)
    for _ in range(small):
        axis.line(x, v, x, short)
        x = x + small_step
    if last:
        axis.line(at, v, at, long)


def _formats(digits, first, n):
    """For the numbers of an axis one after the other: the text of each."""
    before, after = digits
    if after == NONE:
        return lambda x: fixed(x, before + 2, 0, -n)[:before + 1]
    if after == 0:
        return lambda x: fixed(x, before + 2, 0)[:before + 1]
    if before:
        return lambda x: fixed(x, before + after + 2, after)
    # all numbers below 1: without a zero before the point
    limit = F(0.5) * power(-after)
    positive = [first > 0]

    def text(x):
        if not positive[0]:
            if x <= -limit:
                return fixed(x, after + 2, after)
            if x < limit:
                return fixed(x, 2, 0)[:1]
            positive[0] = True
        return fixed(x, after + 1, after)
    return text


def _labels(gr, axis, u, w, per_cm, height, side, digits, angle, first, step,
            n, text):
    """Numbers and text of an axis below w[0] (side 1), above w[1] (2) or
    both (3)."""
    below, above = side != 2, side != 1
    size_x, size_y = height * per_cm[0], height * per_cm[1]
    gap_x, gap_y = size_x * F(2), size_y * F(2)
    highest, fx, fy = u[1], ONE, ONE
    if u[0] > u[1]:
        highest, fx, gap_x, size_x = u[0], -ONE, -gap_x, -size_x
    left, right = u[0] - gap_x, u[1] + gap_x
    if w[0] > w[1]:
        fy, gap_y, size_y = -ONE, -gap_y, -size_y
    widest, along_y = ZERO, ZERO
    bottom = top = ZERO
    if digits != (0, 0):
        a = PI / F(180) * angle
        s, c = _sin(a), _cos(a)
        if abs(s) <= F(5.0e-5):
            s = ZERO
        elif abs(c) <= F(5.0e-5):
            c = ZERO
        sh, ch = s * height, c * height
        along_y, along_x = sh * per_cm[1] * fy, ch * per_cm[0] * fx
        across_y, across_x = ch * per_cm[1] * fy, sh * per_cm[0] * fx
        if c >= 0:
            low = bottom = w[0] - gap_y - across_y
            high = w[1] + gap_y
            top = high + across_y
        else:
            low = w[0] - gap_y
            bottom = low + across_y
            high = top = w[1] + gap_y - across_y
        number = _formats(digits, first, n)
        step_x = fx * step
        count = whole_part((highest + F(2.0e-4) * per_cm[0] - first) / step)
        for k in range(count + 1):
            x = first + step * F(k)
            label = number(x).lstrip(" ") or " "
            chars = F(len(label)) - SPACE
            size = chars * along_x
            y1, y2 = low, high
            if s == 0:
                x1 = x2 = x - size / F(2)
            elif below == (s > 0):
                x1 = x - size + across_x / F(2)
                x2 = x1 + size if side == 3 else x1
            else:
                x1 = x + across_x / F(2)
                x2 = x1 - size if side == 3 else x1
            if s > 0:
                y1 = low - chars * along_y
            elif s < 0:
                y2 = high - chars * along_y
            if s >= 0:
                ends = ((x1 - across_x, x2 + size) if c >= 0
                        else (x2 + size - across_x, x1))
            else:
                ends = ((x1 + size, x2 - across_x) if c <= 0
                        else (x2, x1 + size - across_x))
            # numbers that would stand out of the ends of the axis
            if ((x - step_x) - left) * fx < 0 and (ends[0] - left) * fx < 0:
                continue
            if ((x + step_x) - right) * fx > 0 and (ends[1] - right) * fx > 0:
                continue
            widest = max(widest, chars)
            if below:
                axis.text(x1, y1, label)
            if above:
                axis.text(x2, y2, label)
    turn = ZERO if axis.along_x else F(90)
    if widest != 0:
        extra = fy * abs(widest * along_y)
        if digits[1] == NONE and n != 0:
            # the power of ten of all numbers, at the end of the axis
            label = whole(n, 3).lstrip(" ")
            small = F(2) / F(3)
            xe = right - (F(len(label)) - SPACE) * small * size_x
            x1 = xe - F(3) * size_x
            gap_y = gap_y / F(2)
            up = (ONE - F(2) / F(3) * small) * size_y
            bottom = bottom - extra - gap_y - size_y
            high = top + extra + gap_y
            top = high + size_y
            places = ([bottom] if below else []) + ([high] if above else [])
            gr.grchrc(height, turn)
            for y in places:
                axis.text(x1, y, "*10")
            gr.grchrc(small * height, turn)
            for y in places:
                axis.text(xe, y + up, label)
        else:
            bottom, top = bottom - extra, top + extra
    else:
        bottom, top = w
        gap_y = gap_y + size_y
    if text:
        room = whole_part((right - left) / size_x + SPACE)
        name = "X" if axis.along_x else "Y"
        if room > 0:
            if len(text) > room:
                print("GRAXS: the text of the %s axis is cut, it is too "
                      "long." % name)
                text = text[:room]
            x1 = (left + right) * F(0.5)
            down = below if axis.along_x else side == 1
            y = bottom - gap_y - size_y if down else top + gap_y
            gr.gks.align = (2, 4)
            gr.grchrc(height, turn)
            axis.text(x1, y, text)
            gr.gks.align = (0, 4)
        else:
            print("GRAXS: no room for the text of the %s axis." % name)
    gr.grchrc(height, angle if axis.along_x else angle + F(90))
