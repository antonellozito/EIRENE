"""Runs the program and draws its pictures until both have ended."""

import os
import queue
import shutil
import signal

from . import backend
from .pictures import Pictures, empty_file


def run(name, command, device):
    """Exit status of the program, 128 + signal as in a shell."""
    if shutil.which(command[0]) is None:
        print("%s: no program %s" % (name, command[0]), flush=True)
        return 127
    empty_file(name, device)
    try:
        back = backend.Backend(command)
    except OSError as err:
        print("%s: no pictures, no temporary folder for the Python "
              "graphics: %s" % (name, err), flush=True)
        os.execvp(command[0], command)
    try:
        try:
            back.start()
        except OSError as err:
            print("%s: %s" % (name, err), flush=True)
            return 127
        _signals(back.program)
        if device.window:
            from . import window
            status = window.run(name, back, device)
        else:
            pictures = Pictures(name, device)
            status = Loop(back, pictures).until_end()
            pictures.close()
    finally:
        back.stop()
    return status if status >= 0 else 128 - status


def _signals(program):
    """Ctrl-C reaches the program too, and a stop of this process (batch
    systems, mpirun) is passed on: the program ends, then the pictures."""
    signal.signal(signal.SIGINT, lambda *_: None)
    for number in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(number, lambda sig, _: program.send_signal(sig))


class Loop:
    """Gives the messages of the program to its pictures."""

    def __init__(self, back, pictures):
        self.back, self.pictures = back, pictures
        self.pending = {"eof", "exit"}
        self.status = 1

    def step(self, wait):
        """One event; False if there is none."""
        try:
            event = self.back.events.get(wait)
        except queue.Empty:
            return False
        if event[0] == "message":
            self.pictures.message(*event[1:])
        elif event[0] == "error":
            self.pictures.error(event[1])
        else:
            self.pending.discard(event[0])
            if event[0] == "exit":
                self.status = event[1]
        return True

    def until_end(self):
        while self.pending:
            self.step(True)
        return self.status
