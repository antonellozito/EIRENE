"""The messages of the GR calls on the FIFO of the Fortran side
(../*.f90): number and length of the data (int32 each), then the data, in
the byte order of the machine."""

import struct

import numpy as np

MAGIC = 1196576848
HELLO, BYE = 1, 4
TYPES = {"i4": "=i4", "r4": "=f4"}

# Number -> name and data: i4, r4, str (int32 length and bytes), or an
# array i4[count], r4[count] with count a product of fields before it
SPECS = {
    1: ("hello", "magic:i4"),
    4: ("bye", ""),
    10: ("grnxtf", ""),
    11: ("gr90dg", ""),
    20: ("moves", "n:i4 pen:i4[n] x:r4[n] y:r4[n]"),
    21: ("grln", "n:i4 x:r4[n] y:r4[n]"),
    22: ("grdsh", "a1:r4 a2:r4 a3:r4"),
    23: ("grspts", "spots:i4"),
    24: ("grnwpn", "pen:i4"),
    25: ("grsclc", "xa:r4 ya:r4 xb:r4 yb:r4"),
    26: ("grsclv", "xa:r4 ya:r4 xb:r4 yb:r4"),
    27: ("grclp", "clip:i4"),
    30: ("graxs", "lopt:i4 option:str lx:i4 text_x:str ly:i4 text_y:str"),
    40: ("grfont", "font:i4"),
    41: ("grchrc", "height:r4 angle:r4"),
    42: ("grtxt", "x:r4 y:r4 length:i4 text:str"),
    43: ("grtxtc", "length:i4 text:str"),
    50: ("grmrks", "height:r4"),
    51: ("grjmps", "x:r4 y:r4 number:i4"),
    52: ("grarrw", "xp:r4 yp:r4 xtip:r4 ytip:r4 length:r4 width:r4 "
                   "code:i4"),
    53: ("grfill", "n:i4 x:r4[n] y:r4[n] style:i4 kind:i4"),
    60: ("gr3dim", "lwork:i4"),
    61: ("gr3net", "ni:i4 nj:i4 x:r4[ni*nj] y:r4[ni*nj] z:r4[ni*nj] "
                   "faces:i4 colour:i4"),
    62: ("gr3axs", "extent:r4[9] values:r4[6] name_x:str name_y:str "
                   "name_z:str upright:i4 kind:i4 colour:i4"),
    63: ("gr3rot", "axis1:str angle1:r4 axis2:str angle2:r4 axis3:str "
                   "angle3:r4"),
    64: ("gr3plo", "how:str"),
    70: ("missing", "name:str"),
}


class ProtocolError(Exception):
    pass


def _fields(spec):
    out = []
    for item in spec.split():
        kind, _, count = item.split(":")[1].rstrip("]").partition("[")
        out.append((item.split(":")[0], kind, count))
    return out


FIELDS = {number: _fields(spec) for number, (_, spec) in SPECS.items()}


def decode(number, data):
    """Name and values of a message."""
    if number not in SPECS:
        raise ProtocolError("unknown message %d" % number)
    values, at = {}, 0
    try:
        for name, kind, count in FIELDS[number]:
            if count:
                n = 1
                for factor in count.split("*"):
                    n *= (int(factor) if factor.isdigit()
                          else values[factor])
                values[name] = np.frombuffer(data, TYPES[kind], n, at)
                at += 4 * n
            elif kind == "r4":
                # 32 bit reals all the way
                values[name] = np.frombuffer(data, "=f4", 1, at)[0]
                at += 4
            else:
                values[name] = struct.unpack_from("=i", data, at)[0]
                at += 4
                if kind == "str":
                    n = values[name]
                    values[name] = data[at:at + n].decode("latin-1")
                    at += n
    except (struct.error, ValueError) as err:
        raise ProtocolError("message %d too short (%s)" % (number, err))
    if number == HELLO and values["magic"] != MAGIC:
        raise ProtocolError("wrong first message")
    return SPECS[number][0], values


def _read(stream, n):
    parts = []
    while n > 0:
        part = stream.read(n)
        if not part:
            break
        parts.append(part)
        n -= len(part)
    return b"".join(parts)


def messages(stream):
    """Number and data of the messages up to the end of the stream; one
    that is cut off there (the program was stopped) is left out."""
    while True:
        head = _read(stream, 8)
        if len(head) < 8:
            return
        number, size = struct.unpack("=ii", head)
        if size < 0:
            raise ProtocolError("wrong length of message %d" % number)
        data = _read(stream, size)
        if len(data) < size:
            return
        yield number, data
