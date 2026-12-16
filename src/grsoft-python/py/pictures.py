"""The pictures of a program from its messages to the file and the window."""

import os

from . import calls, devices, postscript, protocol


def empty_file(name, device):
    """As GR: an empty file until the first picture. Called before the
    program starts: with MPI every process has its own Pictures, and only
    those of the first one draw and may touch the file afterwards."""
    if device.file is not None:
        try:
            open(devices.FILE, "w").close()
        except OSError as err:
            print("%s: cannot write %s: %s" % (name, devices.FILE, err),
                  flush=True)
            device.file = None


class Pictures:
    """show: called with each complete page (the window), or None."""

    def __init__(self, name, device, show=None):
        self.name, self.device, self.show = name, device, show
        self.calls = None
        self.writer = None
        self.count = 0
        self.lost = False

    def _file(self, action):
        if self.device.file is None:
            return
        try:
            action()
        except OSError as err:
            print("%s: cannot write %s: %s" % (self.name, devices.FILE, err),
                  flush=True)
            self.device.file = None
            self.writer = None

    def message(self, number, data):
        """An error in the pictures ends them, not the program."""
        if self.lost:
            return
        try:
            if number == protocol.HELLO:
                self._start(data)
            if self.calls is None or self.calls.ended:
                return
            self.calls.feed(number, data)
            self._give(self.calls.pages())
            if self.calls.ended:
                self._give(self.calls.pages(True))
        except Exception as err:
            self.error("%s: %s" % (type(err).__name__, err))

    def error(self, text):
        self.lost = True
        print("%s: no more pictures, error in the Python graphics: %s"
              % (self.name, text), flush=True)

    def _start(self, data):
        """Start of GR; another one in the same program begins the file
        again."""
        self._end()
        self.calls = calls.Calls()
        self.count = 0

    def _give(self, pages):
        for page in pages:
            self.count += 1
            self._file(lambda: self._write(page))
            if self.show is not None:
                self.show(page)

    def _write(self, page):
        if self.writer is None:
            self.writer = postscript.Writer(
                devices.FILE, self.device.file == devices.GREY)
        self.writer.page(page)

    def _end(self):
        if self.calls is not None and not self.calls.ended and not self.lost:
            # the program stopped without the end of GR
            self._give(self.calls.pages(True))
        if self.writer is not None:
            self._file(self.writer.close)
            self.writer = None
        self.calls = None

    def close(self):
        try:
            self._end()
        except Exception as err:
            self.error("%s: %s" % (type(err).__name__, err))
        if self.count and self.device.file is not None:
            print("%s: %d picture%s in %s" % (
                self.name, self.count, "" if self.count == 1 else "s",
                os.path.abspath(devices.FILE)), flush=True)
