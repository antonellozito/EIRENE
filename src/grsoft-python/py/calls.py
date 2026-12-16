"""The GR calls of the Fortran side made on the Python GR."""

import numpy as np

from . import protocol
from .gr import Gr

# overflow of 32 bit reals as in Fortran, without a message
np.seterr(all="ignore")


class Calls:
    """Draws the messages one after the other; pages() gives each page when
    it is complete."""

    def __init__(self):
        self.gr = Gr()
        self.given = 0
        self.told = set()
        self.ended = False

    def feed(self, number, data):
        name, values = protocol.decode(number, data)
        getattr(self, "_" + name, self._same)(name, values)

    def pages(self, all_of_them=False):
        """The complete pages not given yet."""
        if all_of_them:
            self.gr.grend()
        pages = self.gr.gks.pages
        end = len(pages)
        if not all_of_them and self.gr.gks.page is not None:
            end -= 1
        new = pages[self.given:end]
        pages[self.given:end] = [None] * len(new)      # not kept in memory
        self.given = end
        return new

    def _same(self, name, values):
        """A call with the same arguments on both sides."""
        getattr(self.gr, name)(*values.values())

    def _hello(self, name, values):
        pass

    def _bye(self, name, values):
        self.gr.grend()
        self.ended = True

    def _moves(self, name, v):
        self.gr.pen_moves(v["pen"], v["x"], v["y"])

    def _grln(self, name, v):
        self.gr.polyline(v["x"], v["y"])

    def _graxs(self, name, v):
        self.gr.graxs(_cut(v["lopt"], v["option"]),
                      _cut(v["lx"], v["text_x"]), _cut(v["ly"], v["text_y"]))

    def _grtxt(self, name, v):
        self.gr.grtxt(v["x"], v["y"], _cut(v["length"], v["text"]))

    def _grtxtc(self, name, v):
        self.gr.grtxtc(_cut(v["length"], v["text"]))

    def _grfill(self, name, v):
        self.gr.grfill(v["x"], v["y"], v["style"], v["kind"])

    def _gr3net(self, name, v):
        shape = v["ni"], v["nj"]
        self.gr.gr3net(*(v[c].reshape(shape) for c in "xyz"), v["faces"],
                       v["colour"])

    def _gr3axs(self, name, v):
        extent = v["extent"].reshape(3, 3).T
        values = v["values"].reshape(2, 3).T
        self.gr.gr3axs(extent, values,
                       [v["name_x"], v["name_y"], v["name_z"]],
                       bool(v["upright"]), v["kind"], v["colour"])

    def _gr3rot(self, name, v):
        turns = [(v["axis%d" % i].strip(), v["angle%d" % i])
                 for i in (1, 2, 3)]
        if any(axis not in ("X", "Y", "Z") for axis, _ in turns):
            self._missing(name, {"name": "GR3ROT about other axes than X, Y "
                                         "and Z"})
            return
        self.gr.gr3rot(turns)

    def _missing(self, name, v):
        if v["name"] not in self.told:
            self.told.add(v["name"])
            print("GR: %s is not drawn by the Python graphics, only by the "
                  "GR library." % v["name"])


def _cut(length, text):
    """The first characters of a text, all for a length below 0."""
    return text if length < 0 else text[:length]
