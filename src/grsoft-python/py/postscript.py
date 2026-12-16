"""PostScript file of the GR pictures, one page per picture: what GR writes
for the devices 61 (grey) and 62 (colour)."""

DASHES = {1: "[]", 2: "[60 40]", 3: "[0 30]", 4: "[60 30 0 30]"}

# outlines of the markers, in 1/600 inch for the marker size 1: steps of the
# pen from the middle, the first one without drawing
OUTLINES = {
    "up": "0 28 -24 -42 48 0 -24 42",
    "down": "0 -28 -24 42 48 0 -24 -42",
    "left": "-14 0 42 -24 0 48 -42 -24",
    "right": "28 0 -42 -24 0 48 42 -24",
    "square": "0 24 24 0 0 -48 -48 0 0 48 24 0",
    "diamond": "0 24 -24 -24 24 -24 24 24 -24 24",
    "tie": "0 0 -30 24 0 -48 60 48 0 -48 -30 24",
    "glass": "0 0 -24 30 48 0 -48 -60 48 0 -24 30",
    "star": "0 24 14 -43.4 -36.8 26.8 45.6 0 -36.8 -26.8 14 43.4 14 -43.4",
    "cross": "0 24 8 0 0 -16 16 0 0 -16 -16 0 0 -16 -16 0 0 16 -16 0 0 16"
             " 16 0 0 16 8 0",
    "eight": "0 24 16 0 8 -8 0 -32 -8 -8 -32 0 -8 8 0 32 8 8 16 0"}
LINES = {"plus": "0 0 -24 0 48 0 -24 0 0 24 0 -48",
          "times": "0 0 -24 24 48 -48 -24 24 -24 -24 48 48"}

# marker types: what is drawn, filled (F, with
# the inner part of the star S) or empty (E)
MARKERS = {-20: "eight E", -19: "cross E", -18: "right F", -17: "left F",
           -16: "double", -15: "star S", -14: "star E", -13: "diamond F",
           -12: "diamond E", -11: "glass F", -10: "glass E", -9: "tie F",
           -8: "tie E", -7: "square F", -6: "square E", -5: "down F",
           -4: "down E", -3: "up F", -2: "up E", -1: "circle F", 0: "dot",
           1: "dot", 2: "plus", 3: "star S", 4: "circle E", 5: "times"}


def _prologue():
    out = ["/GRpages 80 dict def GRpages begin",
           "/m {moveto} bind def /r {rlineto} bind def",
           "/n {newpath moveto} bind def /s {stroke} bind def",
           "/f {closepath eofill} bind def /c {setrgbcolor} bind def",
           "/g {setgray} bind def /w {setlinewidth} bind def",
           "/d {0 setdash setlinecap} bind def",
           "% markers: size, angle; x y begin a marker",
           "/size 1 def /angle 0 def",
           "/M {/angle exch def /size exch def} bind def",
           "/at {/y exch def /x exch def gsave x y translate angle rotate"
           " x neg y neg translate} bind def",
           "/P {size mul exch size mul exch x y n rmoveto} bind def",
           "/L {size mul exch size mul exch rlineto} bind def",
           "/ring {newpath x y 24 size mul 0 360 arc} bind def",
           "/empty {gsave closepath 1 setgray eofill grestore stroke"
           " grestore} bind def",
           "/full {gsave closepath eofill grestore stroke grestore}"
           " bind def",
           "/solid {gsave fill grestore stroke grestore} bind def"]
    for name, steps in {**OUTLINES, **LINES}.items():
        steps = steps.split()
        path = ["%s %s %s" % (steps[i], steps[i + 1], "L" if i else "P")
                for i in range(0, len(steps), 2)]
        if name in OUTLINES:
            path.append("closepath")
        out.append("/%s {%s} bind def" % (name, " ".join(path)))
    for number, what in MARKERS.items():
        name, _, fill = what.partition(" ")
        if name == "double":
            body = ("at up gsave 1 setgray eofill grestore down gsave"
                    " 1 setgray eofill grestore up stroke down stroke"
                    " grestore")
        elif name == "dot":
            body = "at newpath x y size 0 360 arc f grestore"
        elif not fill:
            body = "at %s stroke grestore" % name
        else:
            body = "at %s %s" % ("ring" if name == "circle" else name,
                                 {"F": "full", "E": "empty",
                                  "S": "solid"}[fill])
        out.append("/K%d {%s} bind def" % (number + 20, body))
    out.append("end")
    return "\n".join(out) + "\n"


class Writer:
    """The file path, written page after page."""

    def __init__(self, path, grey=False):
        self.path, self.grey = path, grey
        self.left = 18 if grey else 21
        self.pages = 0
        self.file = open(path, "w", encoding="ascii")

    def _header(self, size):
        width, height = (int(v * 72 / 600 + 0.5) for v in size)
        self.top = 15 + width
        self.file.write(
            "%%!PS-Adobe-3.0\n%%%%Creator: GR graphics of Eirene in Python\n"
            "%%%%Pages: (atend)\n%%%%BoundingBox: %d 15 %d %d\n"
            "%%%%EndComments\n%%%%BeginProlog\n%s%%%%EndProlog\n"
            % (self.left, self.left + height, self.top, _prologue()))

    def page(self, page):
        if not self.pages:
            self._header(page.size)
        self.pages += 1
        right, top = (int(v + 0.5) + 2 for v in page.size)
        out = ["%%%%Page: %d %d" % (self.pages, self.pages),
               "GRpages begin save",
               "%d %d translate -90 rotate 72 600 div dup scale"
               % (self.left, self.top),
               "0 setlinecap 1 setlinejoin",
               "-2 -2 n -2 %d lineto %d %d lineto %d -2 lineto closepath clip"
               % (top, right, top, right)]
        self._state = {}
        for item in page.items:
            getattr(self, "_" + item[0])(out, *item[1:])
        out.append("showpage restore end\n")
        self.file.write("\n".join(out))
        self.file.flush()

    def close(self):
        if not self.pages:
            self.file.write("%!PS-Adobe-3.0\n%%Creator: GR graphics of Eirene"
                            " in Python\n%%Pages: 0\n%%EndComments\n")
        else:
            self.file.write("%%%%Trailer\n%%%%Pages: %d\n%%%%EOF\n"
                            % self.pages)
        self.file.close()

    def _set(self, out, what, text):
        if self._state.get(what) != text:
            self._state[what] = text
            out.append(text)

    def _colour(self, out, rgb):
        red, green, blue = (float(v) for v in rgb)
        self._set(out, "colour", "%.4g g" % (
            0.3 * red + 0.59 * green + 0.11 * blue) if self.grey
            else "%.4g %.4g %.4g c" % (red, green, blue))

    def _lines(self, out, x, y, start, width, ltype, rgb):
        self._colour(out, rgb)
        self._set(out, "width", "%.4g w" % (4 * float(width)))
        self._set(out, "dash", "%d %s d" % (ltype != 1, DASHES[ltype]))
        ends = list(start[1:]) + [len(x)]
        for a, b in zip(start, ends):
            out.append(_path(x[a:b], y[a:b]) + " s")

    def _area(self, out, x, y, rgb):
        self._colour(out, rgb)
        out.append(_path(x, y) + " f")

    def _markers(self, out, x, y, kind, size, angle, width, rgb):
        self._colour(out, rgb)
        self._set(out, "width", "%.4g w" % (4 * float(width)))
        self._set(out, "dash", "0 [] d")
        self._set(out, "marker", "%.4g %.4g M" % (float(size), float(angle)))
        out.extend("%d %d K%d" % (a, b, kind + 20)
                   for a, b in zip(x.tolist(), y.tolist()))


def _path(x, y):
    x, y = x.tolist(), y.tolist()
    words = ["%d %d n" % (x[0], y[0])]
    for k in range(1, len(x)):
        dx, dy = x[k] - x[k - 1], y[k] - y[k - 1]
        # a line without length: a dot of one step
        words.append("%d %d r" % (dx, dy) if dx or dy else "1 0 r -1 0 r")
        if k % 8 == 0:
            words.append("\n")
    return " ".join(words)
