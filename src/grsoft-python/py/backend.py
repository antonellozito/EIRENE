"""Runs eirobj, tria or triageom with a FIFO for its GR calls. The program
keeps the terminal and the output streams of this process."""

import os
import queue
import shutil
import signal
import subprocess
import tempfile
import threading

from . import protocol, requirements


class Backend:
    """events: ("message", number, data), ("error", text), ("eof",) at the
    end of the messages and ("exit", status) at the end of the program."""

    def __init__(self, command):
        self.command = command
        self.events = queue.Queue()
        self.program = None
        self._folder = tempfile.mkdtemp(prefix="eirenepy-")
        self._fifo = os.path.join(self._folder, "gr.fifo")
        self._opened = threading.Event()

    def start(self):
        os.mkfifo(self._fifo, 0o600)
        # the reader must wait at the FIFO before the program opens it
        threading.Thread(target=self._read, daemon=True).start()
        # with SIGPIPE ignored the program goes on if this process ends
        self.program = subprocess.Popen(
            self.command, restore_signals=False,
            env=requirements.child_environment(EIRENE_PY_FIFO=self._fifo))
        threading.Thread(target=self._wait, daemon=True).start()

    def _read(self):
        with open(self._fifo, "rb", buffering=0) as stream:
            self._opened.set()
            try:
                for number, data in protocol.messages(stream):
                    self.events.put(("message", number, data))
            except protocol.ProtocolError as err:
                self.events.put(("error", str(err)))
                while stream.read(65536):
                    pass    # the program does not wait for this process
        self.events.put(("eof",))

    def _wait(self):
        status = self.program.wait()
        if not self._opened.is_set():
            # no picture: the program never opened the FIFO
            try:
                os.close(os.open(self._fifo, os.O_WRONLY | os.O_NONBLOCK))
            except OSError:
                self.events.put(("eof",))
        self.events.put(("exit", status))

    def stop(self):
        """End the program if it still runs, remove the FIFO."""
        if self.program is not None and self.program.poll() is None:
            for sig in (signal.SIGTERM, signal.SIGKILL):
                self.program.send_signal(sig)
                try:
                    self.program.wait(5.0)
                    break
                except subprocess.TimeoutExpired:
                    continue
        shutil.rmtree(self._folder, ignore_errors=True)
