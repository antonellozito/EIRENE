"""Window with the pictures, one after the other: a click or the space bar
shows the next one, backspace the one before; the right button or q closes
the window. The program does not wait for it."""

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer
from PySide6.QtGui import (QBrush, QColor, QPainter, QPainterPath, QPen,
                           QPolygonF)
from PySide6.QtWidgets import QApplication, QWidget

from . import postscript
from .page import DASHES
from .pictures import Pictures
from .run import Loop


class Window(QWidget):
    def __init__(self, name):
        super().__init__()
        self.name = name
        self.pages = []
        self.at = 0
        self.running = True
        self.closed = False
        self.setAttribute(Qt.WA_OpaquePaintEvent)

    def add(self, page):
        if self.closed:
            return
        self.pages.append(page)
        if len(self.pages) == 1:
            self._fit(page)
            self.show()
            self.raise_()
        self._title()

    def _fit(self, page):
        """The real size of the picture, or what fits on the screen."""
        screen = self.screen()
        room = screen.availableGeometry()
        dots = screen.logicalDotsPerInch() / 600.0
        scale = min(dots, 0.9 * room.width() / page.size[0],
                    0.9 * room.height() / page.size[1])
        self.resize(int(page.size[0] * scale), int(page.size[1] * scale))

    def _title(self):
        self.setWindowTitle("%s: picture %d of %d%s" % (
            self.name, self.at + 1, len(self.pages),
            "" if not self.running else " (running)"))

    def finished(self):
        self.running = False
        self._title()

    def _go(self, step):
        at = self.at + step
        if at == len(self.pages) and not self.running:
            self.close()        # after the last picture, as GR
        elif 0 <= at < len(self.pages):
            self.at = at
            self._title()
            self.update()

    def closeEvent(self, event):
        self.closed = True
        self.pages = []
        event.accept()

    def mousePressEvent(self, event):
        if event.button() == Qt.RightButton:
            self.close()
        else:
            self._go(1)

    def keyPressEvent(self, event):
        if event.key() == Qt.Key_Q:
            self.close()
        elif event.key() in (Qt.Key_Space, Qt.Key_Return, Qt.Key_Right,
                             Qt.Key_PageDown):
            self._go(1)
        elif event.key() in (Qt.Key_Backspace, Qt.Key_Left, Qt.Key_PageUp):
            self._go(-1)

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing)
        painter.fillRect(self.rect(), Qt.white)
        if self.pages:
            draw(painter, self.pages[self.at], self.width(), self.height())
        painter.end()


def draw(painter, page, width, height):
    """The page as large as fits, in the middle."""
    scale = min(width / page.size[0], height / page.size[1])
    painter.translate((width - scale * page.size[0]) / 2,
                      (height + scale * page.size[1]) / 2)
    painter.scale(scale, -scale)
    painter.setClipRect(QRectF(-2, -2, page.size[0] + 4, page.size[1] + 4))
    for item in page.items:
        {"lines": _lines, "area": _area, "markers": _markers}[item[0]](
            painter, scale, *item[1:])


def _pen(scale, rgb, width, ltype=1):
    """Width in 1/150 inch as in the file, at least one dot."""
    pen = QPen(QColor.fromRgbF(*(float(v) for v in rgb)),
               max(4 * float(width), 1 / scale))
    pen.setJoinStyle(Qt.RoundJoin)
    pen.setCapStyle(Qt.FlatCap if ltype == 1 else Qt.RoundCap)
    if ltype != 1:
        pen.setDashPattern([max(v, 0.01) / pen.widthF()
                            for v in DASHES[ltype]])
    return pen


def _polygon(x, y):
    return QPolygonF([QPointF(a, b) for a, b in zip(x.tolist(), y.tolist())])


def _lines(painter, scale, x, y, start, width, ltype, rgb):
    painter.setPen(_pen(scale, rgb, width, ltype))
    painter.setBrush(Qt.NoBrush)
    for a, b in zip(start, list(start[1:]) + [len(x)]):
        line = _polygon(x[a:b], y[a:b])
        if b - a == 2 and line[0] == line[1]:
            line[1] += QPointF(1, 0)
        painter.drawPolyline(line)


def _area(painter, scale, x, y, rgb):
    painter.setPen(Qt.NoPen)
    painter.setBrush(QBrush(QColor.fromRgbF(*(float(v) for v in rgb))))
    painter.drawPolygon(_polygon(x, y), Qt.OddEvenFill)


def _outline(steps, closed, size):
    """The steps of the pen of a marker; the first one draws nothing."""
    path, at = QPainterPath(), QPointF(0, 0)
    steps = [float(s) * size for s in steps.split()]
    for k in range(0, len(steps), 2):
        at += QPointF(steps[k], steps[k + 1])
        if k:
            path.lineTo(at)
        else:
            path.moveTo(at)
    if closed:
        path.closeSubpath()
    path.setFillRule(Qt.OddEvenFill)
    return path


def _marker(kind, size):
    """Parts of a marker: outline and filling (F full, E white, None)."""
    name, _, fill = postscript.MARKERS[kind].partition(" ")
    if name == "dot":
        path = QPainterPath()
        path.addEllipse(QPointF(0, 0), size, size)
        return [(path, "dot")]
    if name == "circle":
        path = QPainterPath()
        path.addEllipse(QPointF(0, 0), 24 * size, 24 * size)
        return [(path, fill)]
    if name == "double":
        up, down = (_outline(postscript.OUTLINES[n], True, size)
                    for n in ("up", "down"))
        return [(up, "white"), (down, "white"), (up, None), (down, None)]
    if fill:
        path = _outline(postscript.OUTLINES[name], True, size)
        if fill == "S":
            path.setFillRule(Qt.WindingFill)
        return [(path, fill)]
    return [(_outline(postscript.LINES[name], False, size), None)]


def _markers(painter, scale, x, y, kind, size, angle, width, rgb):
    pen = _pen(scale, rgb, width)
    colour = QBrush(pen.color())
    parts = _marker(kind, float(size))
    for a, b in zip(x.tolist(), y.tolist()):
        painter.save()
        painter.translate(a, b)
        painter.rotate(float(angle))
        for path, fill in parts:
            painter.setPen(Qt.NoPen if fill in ("dot", "white") else pen)
            painter.setBrush(Qt.NoBrush if fill is None else
                             QBrush(Qt.white) if fill in ("E", "white")
                             else colour)
            painter.drawPath(path)
        painter.restore()


def run(name, back, device):
    """The program with its pictures in the window and in the file; ends
    when the program has ended and the window is closed."""
    app = QApplication([name])
    app.setQuitOnLastWindowClosed(False)
    shown = Window(name)
    pictures = Pictures(name, device, shown.add)
    loop = Loop(back, pictures)
    timer = QTimer()

    def work():
        for _ in range(200):
            if not loop.pending or not loop.step(False):
                break
        if not loop.pending and shown.running:
            pictures.close()
            shown.finished()
        if not shown.running and not shown.isVisible():
            timer.stop()
            app.quit()

    timer.timeout.connect(work)
    timer.start(20)
    app.exec()
    return loop.status
