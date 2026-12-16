"""Command line of the Python graphics of Eirene and Triang.

Any Python 3 syntax up to the requirements check, so that an old
interpreter still prints the requirements message.
"""

import argparse
import os
import sys

from . import requirements

DESCRIPTION = """\
Python graphics of Eirene and Triang, in place of the GR and GKS libraries.
scripts/eirobj and scripts/triang start it for the programs eirobj, tria
and triageom. The pictures go where GRSOFT_DEVICE says: 62 (colour) or 61
(grey) the PostScript file gli.eps in the current directory, 211 or 210 a
window; two numbers for both, as in "211 62"."""


def _parse(argv):
    ap = argparse.ArgumentParser(
        prog="eirobj", description=DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--info", action="store_true",
                    help="print the Python, its modules and the output")
    ap.add_argument("--exec", nargs=argparse.REMAINDER, metavar="COMMAND",
                    help="run the rest of the line (the program, with a "
                    "prefix such as time or a debugger) with its pictures")
    args = ap.parse_args(argv)
    if not args.info and not args.exec:
        ap.error("--exec and a command are needed")
    return args


def _name(command):
    for word in command:
        if os.path.basename(word) in ("eirobj", "tria", "triageom"):
            return os.path.basename(word)
    return os.path.basename(command[0])


def _info():
    from .devices import Devices
    device = Devices()
    found = requirements.problems(device.window, display=False)
    print("Python        %s (%s)" % (sys.version.split()[0], sys.executable))
    print("Requirements  %s" % ("; ".join(found) if found else "complete"))
    print("Pictures      %s" % (", ".join(
        (["gli.eps"] if device.file else [])
        + (["window"] if device.window else [])) or "none"))
    return 0


def main(argv=None):
    requirements.reexec_with_session_python()
    args = _parse(sys.argv[1:] if argv is None else argv)
    if args.info:
        return _info()
    name = _name(args.exec)
    found = requirements.problems(False)
    if found:
        # the program runs without pictures rather than not at all
        print("%s: Warning: no pictures, the Python graphics need %s. "
              "install_python installs the SOLPS-ITER Python with them "
              "(manual, %s)." % (name, "; ".join(found), requirements.MANUAL))
        sys.stdout.flush()
        os.execvpe(args.exec[0], args.exec, requirements.child_environment())
    from .devices import Devices
    device = Devices()
    if device.others:
        print("%s: the output %s of GRSOFT_DEVICE needs the GR library; the "
              "Python graphics have 61, 62, 210 and 211." % (
                  name, " and ".join(str(n) for n in device.others)))
    if device.window:
        device.window = _window_possible(name)
    if device.file is None and not device.window:
        print("%s: no output for the pictures in GRSOFT_DEVICE." % name)
    sys.stdout.flush()
    from . import run
    return run.run(name, args.exec, device)


def _window_possible(name):
    """As with GR the pictures stay on the screen only at a terminal."""
    if not sys.stdin.isatty():
        return False
    if not requirements.display_available():
        print("%s: no display, no window with the pictures." % name)
        return False
    found = requirements.problems(True)
    if found:
        print("%s: no window with the pictures: %s" % (name,
                                                       "; ".join(found)))
    return not found
