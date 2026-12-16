"""Numbers written as by the edit descriptors F, E and I of Fortran."""

from decimal import ROUND_HALF_EVEN, Decimal, localcontext


def fixed(value, width, digits, scale=0):
    """Fw.d with the scale factor scale: value times 10**scale with digits
    decimals; a leading zero only if it fits, stars if nothing fits."""
    value = float(value)
    if value != value:
        return "NaN".rjust(width) if width >= 3 else "*" * width
    if value in (float("inf"), float("-inf")):
        return "*" * width
    with localcontext() as ctx:
        ctx.prec = 400
        number = Decimal(abs(value)).scaleb(scale).quantize(
            Decimal(1).scaleb(-digits), rounding=ROUND_HALF_EVEN)
    text = format(number, "f")
    if not digits:
        text += "."
    negative = str(value).startswith("-")
    if len(text) + negative > width and text.startswith("0."):
        text = text[1:]
        if text == ".":
            return "*" * width
    if negative:
        text = "-" + text
    return text.rjust(width) if len(text) <= width else "*" * width


def whole(value, width):
    """Iw"""
    text = str(value)
    return text.rjust(width) if len(text) <= width else "*" * width


def mantissa(value):
    """The first six digits of a positive number, as a whole number, and
    the power of ten that belongs to them."""
    text = "%.5e" % float(value)
    digits, power = text.split("e")
    return int(digits.replace(".", "")), int(power) - 5
