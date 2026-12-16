"""Entry point of the Python graphics of Eirene and Triang, run as
python $SOLPSTOP/modules/Eirene/src/grsoft-python/py --exec PROGRAM

Any Python 3 syntax up to the requirements check, so that an old
interpreter still prints the requirements message.
"""

import os
import sys

if not __package__:
    # run as a directory: load it as the package eirene_gr, and not its
    # modules as top-level modules
    import importlib.util
    _here = os.path.dirname(os.path.realpath(__file__))
    sys.path = [p for p in sys.path
                if os.path.realpath(p or ".") != _here]
    _spec = importlib.util.spec_from_file_location(
        "eirene_gr", os.path.join(_here, "__init__.py"),
        submodule_search_locations=[_here])
    sys.modules["eirene_gr"] = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(sys.modules["eirene_gr"])


def main():
    from eirene_gr import command  # the requirements check comes first
    return command.main()

if __name__ == "__main__":
    sys.exit(main())
