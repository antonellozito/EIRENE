"""The output of the pictures, chosen with GRSOFT_DEVICE as for the GR
library: one or two numbers, from this variable or else from the file
grsoft.device in the home directory."""

import os
import re

FILE = "gli.eps"
GREY, COLOUR = 61, 62
WINDOWS = (210, 211)


class Devices:
    """file: None, GREY or COLOUR; window: pictures also on the screen;
    others: numbers that only the GR library knows."""

    def __init__(self, text=None):
        self.file, self.window, self.others = None, False, []
        if text is None:
            text = _setting()
        for number in _numbers(text):
            if number in (GREY, COLOUR):
                self.file = self.file or number
            elif number in WINDOWS:
                self.window = True
            elif number not in (0, -1):
                self.others.append(number)


def _setting():
    text = os.environ.get("GRSOFT_DEVICE")
    if text is None:
        try:
            path = os.path.join(os.environ.get("HOME", ""), "grsoft.device")
            with open(path, encoding="latin-1") as f:
                text = f.read(1000)
        except OSError:
            text = ""
    return text


def _numbers(text):
    """The first two numbers; what follows something else does not count."""
    out = []
    for _ in range(2):
        found = re.match(r"\s*([+-]?[0-9]+)", text)
        if not found:
            break
        out.append(int(found.group(1)))
        text = text[found.end():]
    return out
