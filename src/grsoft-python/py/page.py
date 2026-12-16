"""One page of the GR pictures: lines, filled areas and markers in the
order they are drawn, with positions in 1/600 inch."""

import numpy as np

# largest picture in cm
XMAXCM, YMAXCM = np.float32(39.5), np.float32(28.7)
# dash patterns of the line types, in 1/600 inch (1: solid)
DASHES = {2: (60, 40), 3: (0, 30), 4: (60, 30, 0, 30)}


class Page:
    """size: width and height of the picture in 1/600 inch. items: what is
    drawn, tuples whose first element is "lines", "area" or "markers"."""

    def __init__(self, size):
        self.size = size
        self.items = []
        self.empty = True
        self.marker_angle = np.float32(0)

    def lines(self, x, y, start, width, ltype, rgb):
        """Lines through x, y, a new one from each index of start."""
        self.items.append(("lines", x, y, start, width, ltype, rgb))

    def area(self, x, y, rgb):
        """Closed polygon filled by the even-odd rule."""
        self.items.append(("area", x, y, rgb))

    def markers(self, x, y, kind, size, angle, width, rgb):
        self.items.append(("markers", x, y, kind, size, angle, width, rgb))
