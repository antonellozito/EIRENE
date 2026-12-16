"""Interpreter and module check of the Python graphics of Eirene and
Triang, the Python they run with and the Qt libraries of its windows.

Runs on any Python 3 (no f-strings, standard library only), so that the
error message is printed even by an old interpreter. The modules must be
in PYTHON_MODULES of scripts/install_python.
"""

import glob
import json
import os
import re
import shutil
import sys

REQUIRED_PYTHON = (3, 9)
REQUIRED = [("PySide6", "6.4"), ("numpy", "1.21")]
# distributions that provide a module (PySide6-Essentials: the Qt modules of
# the windows, without the add-ons of the whole PySide6)
DISTRIBUTIONS = {"PySide6": ("PySide6_Essentials", "PySide6")}

# Name in messages, the program whose Python graphics are checked, how to
# run it without windows and its part of the manual, set by the program
# started
NAME = "eirobj"
GRAPHICS_OF = "Eirene and Triang"
NO_WINDOW = ""
MANUAL = "section \"Graphics of Eirene and Triang\""

# Settings of other Python and Qt installations that would
# reach the Python graphics: removed for its Python, given back to the
# executables it starts (child_environment)
FOREIGN = ("PYTHONPATH", "PYTHONHOME", "PYTHONSTARTUP", "PYTHONUSERBASE",
           "QT_PLUGIN_PATH", "QT_QPA_PLATFORM_PLUGIN_PATH",
           "QML2_IMPORT_PATH", "QML_IMPORT_PATH", "MPLBACKEND",
           "MATPLOTLIBRC", "LD_PRELOAD", "DYLD_LIBRARY_PATH",
           "DYLD_FRAMEWORK_PATH", "DYLD_FALLBACK_LIBRARY_PATH",
           "DYLD_FALLBACK_FRAMEWORK_PATH", "DYLD_INSERT_LIBRARIES")
SAVED = "SOLPS_PY_ENV"
STAGE = "SOLPS_PY_REEXEC"

# Qt platforms without windows, to which Qt falls back when it cannot use
# the display
WINDOWLESS = ("offscreen", "minimal", "minimalegl", "linuxfb", "eglfs",
              "vkkhrdisplay")
_PROBE = ("from PySide6.QtWidgets import QApplication; "
          "a = QApplication(['solps']); "
          "print('SOLPS_QT_PLATFORM=' + a.platformName())")

# Linux: system libraries for the Qt windows that the system lacks, put
# there by install_python (provide_qt_libraries)
QT_LIBS = os.path.join(sys.prefix, "qtlibs", "lib")

# conda-forge package of each system library the Qt windows may need,
# by start of the library name (more specific names first)
CONDA_PACKAGES = (
    ("libxcb-cursor.", "xcb-util-cursor"), ("libxcb-image.", "xcb-util-image"),
    ("libxcb-keysyms.", "xcb-util-keysyms"),
    ("libxcb-render-util.", "xcb-util-renderutil"),
    ("libxcb-icccm.", "xcb-util-wm"), ("libxcb-ewmh.", "xcb-util-wm"),
    ("libxcb-util.", "xcb-util"), ("libxcb", "libxcb"),
    ("libxkbcommon", "libxkbcommon"), ("libX11", "xorg-libx11"),
    ("libXau.", "xorg-libxau"), ("libXdmcp.", "xorg-libxdmcp"),
    ("libXext.", "xorg-libxext"), ("libXrender.", "xorg-libxrender"),
    ("libSM.", "xorg-libsm"), ("libICE.", "xorg-libice"),
    ("libEGL.", "libegl"), ("libGLX.", "libglx"), ("libGLdispatch.", "libglvnd"),
    ("libOpenGL.", "libopengl"), ("libGL.", "libgl"),
    ("libfontconfig.", "fontconfig"), ("libfreetype.", "freetype"),
    ("libdbus-1.", "dbus"), ("libglib-2.0.", "libglib"),
    ("libgthread-2.0.", "libglib"), ("libpng16.", "libpng"),
    ("libz.", "libzlib"), ("libzstd.", "zstd"), ("libexpat.", "libexpat"),
    ("libbz2.", "bzip2"), ("liblzma.", "liblzma"), ("libuuid.", "libuuid"),
    ("libpcre2-8.", "pcre2"), ("libbrotli", "brotli"),
    ("libstdc++.", "libstdcxx"), ("libgcc_s.", "libgcc"))
MICROMAMBA = ("https://micro.mamba.pm/api/micromamba/%s/latest",
              "https://github.com/mamba-org/micromamba-releases/releases/"
              "latest/download/micromamba-%s")


def _tuple(version):
    out = []
    for part in version.split("."):
        digits = ""
        for c in part:
            if not c.isdigit():
                break
            digits += c
        out.append(int(digits or 0))
    return tuple(out)


def local_python():
    """The local SOLPS-ITER-specific Python of install_python, or None."""
    env = os.environ
    if not (env.get("SOLPSTOP") and env.get("HOST_NAME")
            and env.get("COMPILER")):
        return None
    path = os.path.join(env["SOLPSTOP"], "lib", "%s.%s" % (
        env["HOST_NAME"], env["COMPILER"]), "python", "bin", "python3")
    return path if os.access(path, os.X_OK) else None


def _saved():
    return json.loads(os.environ.get(SAVED, "{}"))


def _other_python_lib(folder):
    """True for the library folder of another Python installation (a conda
    environment, another interpreter), which holds its own Qt, ICU, ..."""
    real = os.path.realpath(folder)
    for prefix in (sys.prefix, sys.base_prefix):   # a venv and its base
        if real.startswith(os.path.realpath(prefix) + os.sep):
            return False
    return bool(glob.glob(os.path.join(real, "python3*", "os.py"))
                or os.path.isdir(os.path.join(real, "..", "conda-meta")))


def _library_path(path):
    """LD_LIBRARY_PATH for the Python graphics on Linux: the libraries of
    PySide6 first, since LD_LIBRARY_PATH comes before the RUNPATH of its
    wheel, then the system libraries of provide_qt_libraries, and without the
    library folders of other Python installations."""
    first = []
    try:
        import importlib.util
        for name, subs in (("PySide6", ("Qt/lib", "")), ("shiboken6", ("",))):
            spec = importlib.util.find_spec(name)
            if spec is not None and spec.submodule_search_locations:
                root = list(spec.submodule_search_locations)[0]
                first += [os.path.join(root, d) if d else root for d in subs]
    except Exception:
        pass
    first = [d for d in first + [QT_LIBS] if os.path.isdir(d)]
    rest = [d for d in path.split(os.pathsep)
            if d and d not in first and not _other_python_lib(d)]
    return os.pathsep.join(first + rest)


def _foreign_base(target):
    """The series ("3.11") of target when it is the virtual environment of
    install_python made on a base Python not compiled by it (the Python of
    the loaded modules, SOLPS_PYTHON_BASE), whose modules may come through
    PYTHONPATH; else None."""
    prefix = os.path.dirname(os.path.dirname(target))
    if not os.path.exists(os.path.join(prefix, "solps-base")):
        return None
    try:
        with open(os.path.join(prefix, "pyvenv.cfg")) as cfg:
            for line in cfg:
                key, _, value = line.partition("=")
                if key.strip() in ("version", "version_info"):
                    return ".".join(value.strip().split(".")[:2])
    except (IOError, OSError):
        pass
    return None


def _same_series(path, series):
    """The entries of path without those of another Python series (a
    folder pythonX.Y of another X.Y)."""
    return os.pathsep.join(
        d for d in path.split(os.pathsep)
        if d and all(s == series for s in re.findall(r"python(\d+\.\d+)", d)))


def reexec_with_session_python():
    """Run the Python graphics under the SOLPS-ITER Python, whatever other
    Python is installed: the local installation of install_python (else
    $PYTHON, else this interpreter) in isolated mode (no PYTHONPATH,
    PYTHONHOME or user site-packages), without the settings of FOREIGN and,
    on Linux, with the library path of _library_path. On a base Python not
    compiled by install_python, PYTHONPATH is kept without the folders of
    another Python series, and only the user site-packages are left out
    (-s). At most two re-runs;
    the executables started later get the original environment back."""
    env = os.environ
    stage = env.get(STAGE)
    if stage is None:
        target = local_python()
        if target is None and env.get("PYTHON"):
            target = shutil.which(env["PYTHON"])
            if target is None or not os.access(target, os.X_OK):
                fail(["PYTHON is set to " + env["PYTHON"]
                      + ", which is not executable"])
        target = target or sys.executable
        series = _foreign_base(target)
        saved = dict((name, env.get(name)) for name in FOREIGN + ("QT_API",))
        for name in FOREIGN:
            env.pop(name, None)
        if series is not None and saved.get("PYTHONPATH"):
            path = _same_series(saved["PYTHONPATH"], series)
            if path:
                env["PYTHONPATH"] = path
        env["QT_API"] = "pyside6"
        env[SAVED] = json.dumps(saved)
        env[STAGE] = "1"
        os.execv(target, [target, "-I" if series is None else "-s"]
                 + sys.argv)
    if stage == "1" and sys.platform.startswith("linux"):
        path = env.get("LD_LIBRARY_PATH", "")
        new = _library_path(path)
        if new != path:
            saved = _saved()
            saved["LD_LIBRARY_PATH"] = path or None
            env[SAVED] = json.dumps(saved)
            env["LD_LIBRARY_PATH"] = new
            env[STAGE] = "2"
            os.execv(sys.executable, [sys.executable, "-I" if sys.flags.isolated
                                      else "-s"] + sys.argv)


def child_environment(**extra):
    """Environment for the executables: the original one of the user, as
    before reexec_with_session_python, plus extra."""
    env = dict(os.environ)
    saved = json.loads(env.pop(SAVED, "{}"))
    env.pop(STAGE, None)
    for name, value in saved.items():
        if value is None:
            env.pop(name, None)
        else:
            env[name] = value
    env.update(extra)
    return env


def module_version(name):
    """Version of the installed module name: of the distribution that
    provides it, else its __version__ (an exception if it is missing)."""
    import importlib
    import importlib.metadata
    for dist in DISTRIBUTIONS.get(name, (name,)):
        try:
            return importlib.metadata.version(dist)
        except Exception:
            pass
    return importlib.import_module(name).__version__


def problems(windows, extra=(), display=True):
    """List of missing or too old requirements (empty if all is fine);
    extra: (module, minimum version) needed on top of REQUIRED; display:
    with windows, also test that Qt can open them here."""
    found = []
    if sys.version_info < REQUIRED_PYTHON:
        return ["Python (need >= %d.%d)" % REQUIRED_PYTHON]
    import importlib
    for name, minimum in REQUIRED + list(extra):
        if name == "PySide6" and not windows:
            continue   # Qt only for windows: the file needs numpy only
        try:
            version = module_version(name)
            importlib.import_module(name)
        except Exception:
            found.append("%s (need >= %s)" % (name, minimum))
            continue
        if _tuple(version) < _tuple(minimum):
            found.append("%s %s (need >= %s)" % (name, version, minimum))
    if windows and not found:
        try:
            from PySide6 import QtCore, QtGui, QtWidgets  # noqa: F401
        except Exception as err:
            found.append("Qt (" + str(err) + ")")
        else:
            problem = window_problem() if display else None
            if problem:
                found.append("Qt (" + problem + ")")
    return found


def missing_qt_libraries(library_path=None):
    """System libraries that the Qt of PySide6 needs for windows and that
    the library loader cannot find (Linux, from ldd, with library_path as
    LD_LIBRARY_PATH; the current one if None)."""
    if not sys.platform.startswith("linux") or shutil.which("ldd") is None:
        return []
    import importlib.util
    import subprocess
    try:
        spec = importlib.util.find_spec("PySide6")
        root = os.path.join(list(spec.submodule_search_locations)[0], "Qt")
    except Exception:
        return []
    env = dict(os.environ)
    if library_path is not None:
        env["LD_LIBRARY_PATH"] = library_path
    missing = []
    for pattern in ("plugins/platforms/libqxcb.so", "lib/libQt6XcbQpa.so.*",
                    "lib/libQt6Gui.so.*", "lib/libQt6Widgets.so.*"):
        for path in glob.glob(os.path.join(root, pattern)):
            try:
                out = subprocess.run(["ldd", path], stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, env=env,
                                     universal_newlines=True,
                                     timeout=60).stdout
            except Exception:
                continue
            for line in out.splitlines():
                if "not found" in line and line.split()[0] not in missing:
                    missing.append(line.split()[0])
    return missing


def _conda_package(name):
    for start, package in CONDA_PACKAGES:
        if name.startswith(start):
            return package
    return None


def _micromamba(folder):
    """A private micromamba (one static binary) in folder/bin, downloaded
    from conda-forge for this machine; None if not possible."""
    import platform
    import tarfile
    exe = os.path.join(folder, "bin", "micromamba")
    if os.access(exe, os.X_OK):
        return exe
    arch = {"x86_64": "linux-64", "aarch64": "linux-aarch64",
            "arm64": "linux-aarch64", "ppc64le": "linux-ppc64le"}.get(
                platform.machine())
    if arch is None:
        print("No prebuilt libraries for the machine type " + platform.machine())
        return None
    os.makedirs(os.path.dirname(exe), exist_ok=True)
    archive = os.path.join(folder, "micromamba.download")
    for url in MICROMAMBA:
        if _download(url % arch, archive):
            try:
                if tarfile.is_tarfile(archive):
                    with tarfile.open(archive, "r:bz2") as tar:
                        src = tar.extractfile(tar.getmember("bin/micromamba"))
                        with open(exe, "wb") as dst:
                            shutil.copyfileobj(src, dst)
                else:
                    shutil.move(archive, exe)
                os.chmod(exe, 0o755)
                return exe
            except Exception:
                pass
            finally:
                if os.path.exists(archive):
                    os.remove(archive)
    print("The download of micromamba failed (no internet access?)")
    return None


def _download(url, path):
    """url into path, with urllib or else curl; True if it worked."""
    import subprocess
    try:
        import urllib.request
        urllib.request.urlretrieve(url, path)
        return True
    except Exception:
        return subprocess.call(["curl", "-fsSL", "-o", path, url]) == 0


def provide_qt_libraries():
    """install_python on Linux: the system libraries that the Qt windows of
    PySide6 need and that the system lacks, prebuilt from conda-forge by a
    private micromamba (no root, no compiler, no conda of the user) and
    copied into QT_LIBS: only the missing ones, so that the system libraries
    are used where they exist. Returns 0 if nothing is missing any more."""
    import subprocess
    if not sys.platform.startswith("linux"):
        return 0
    folder = os.path.dirname(QT_LIBS)
    env_dir = os.path.join(folder, "env")
    path = os.pathsep.join([QT_LIBS] + [
        d for d in os.environ.get("LD_LIBRARY_PATH", "").split(os.pathsep)
        if d and not _other_python_lib(d)])
    missing = missing_qt_libraries(path)
    if not missing:
        print("All system libraries needed by the Qt windows are present.")
        return 0
    print("System libraries needed by the Qt windows and not found: "
          + ", ".join(missing))
    env = dict((k, v) for k, v in os.environ.items()
               if not k.startswith(("CONDA", "MAMBA", "_CONDA", "_MAMBA",
                                    "PYTHON")))
    env["MAMBA_ROOT_PREFIX"] = os.path.join(folder, "root")
    tried = set()
    try:
        for _ in range(6):
            packages = sorted(set(p for p in map(_conda_package, missing)
                                  if p and p not in tried))
            if not packages:
                break
            exe = _micromamba(folder)
            if exe is None:
                break
            print("Fetching from conda-forge: " + " ".join(packages))
            action = "install" if os.path.isdir(env_dir) else "create"
            if subprocess.call([exe, action, "-y", "-q", "--no-rc",
                                "-r", env["MAMBA_ROOT_PREFIX"], "-p", env_dir,
                                "-c", "conda-forge", "--override-channels"]
                               + packages, env=env) != 0:
                print("micromamba could not fetch " + " ".join(packages))
                break
            tried.update(packages)
            os.makedirs(QT_LIBS, exist_ok=True)
            for name in missing:
                source = os.path.join(env_dir, "lib", name)
                if os.path.exists(source):
                    shutil.copy2(os.path.realpath(source),
                                 os.path.join(QT_LIBS, name))
            missing = missing_qt_libraries(path)
            if not missing:
                break
    finally:
        for d in ("env", "root", "bin"):
            shutil.rmtree(os.path.join(folder, d), ignore_errors=True)
    if missing:
        print("Still not found: " + ", ".join(missing)
              + " (install them with the package manager of the system)")
        return 1
    print("The missing system libraries are in " + QT_LIBS)
    return 0


def display_available():
    """A screen for windows (on Linux an X11 or Wayland display)."""
    if sys.platform.startswith("linux"):
        return bool(os.environ.get("DISPLAY")
                    or os.environ.get("WAYLAND_DISPLAY"))
    return True


def window_problem():
    """None if Qt can open windows here, else the reason. Checked in a
    separate process: Qt stops a process that cannot use the display, or
    falls back to a platform without windows (WINDOWLESS)."""
    import subprocess
    try:
        r = subprocess.run([sys.executable, "-I" if sys.flags.isolated else "-s",
                            "-c", _PROBE],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           universal_newlines=True, timeout=120)
    except Exception as err:
        return "Qt could not be started (%s)" % err
    platform = ""
    for line in r.stdout.splitlines():
        if line.startswith("SOLPS_QT_PLATFORM="):
            platform = line.split("=", 1)[1].strip()
    wanted = os.environ.get("QT_QPA_PLATFORM", "")
    if r.returncode == 0 and platform and (platform not in WINDOWLESS
                                           or wanted.startswith(platform)):
        return None
    text = "Qt cannot open windows on this display"
    if platform:
        text += " (it fell back to its %s platform)" % platform
    reasons = [l.strip() for l in r.stderr.splitlines()
               if l.startswith("qt.") or "platform plugin" in l][:3]
    if reasons:
        text += ": " + " ".join(reasons)
    missing = missing_qt_libraries()
    if missing:
        text += "; system libraries not found: " + ", ".join(missing)
    return text


def fail(found, extra=()):
    v = sys.version_info
    need = ", ".join("%s >= %s" % r for r in REQUIRED + list(extra))
    lines = [
        "%s: the Python of this SOLPS-ITER session cannot run the Python "
        "graphics of %s." % (NAME, GRAPHICS_OF),
        "  Interpreter: %s (Python %d.%d.%d)" % (sys.executable, v[0], v[1],
                                                 v[2]),
        "  Missing or too old: " + "; ".join(found),
        "The Python graphics of %s need Python >= %d.%d with: %s"
        % ((GRAPHICS_OF,) + REQUIRED_PYTHON + (need,)),
    ]
    local = os.path.join(os.environ.get("SOLPSTOP", ""), "lib",
                         "%s.%s" % (os.environ.get("HOST_NAME", ""),
                                    os.environ.get("COMPILER", "")),
                         "python")
    if found and "cannot open windows" in found[0]:
        lines += ["The windows need a display that Qt can use (DISPLAY on "
                  "Linux) and the system",
                  "  libraries listed above; on Linux run install_python "
                  "again, it provides the",
                  "  missing ones." + (" " + NO_WINDOW if NO_WINDOW else "")]
    elif found and all(f.startswith("Qt (") for f in found):
        lines += ["PySide6 is installed, but its Qt libraries cannot be "
                  "loaded: another Qt",
                  "  found first by the system library loader is the usual "
                  "cause; look for one",
                  "  in the library path (%s)." % (
                      "DYLD_LIBRARY_PATH" if sys.platform == "darwin"
                      else "LD_LIBRARY_PATH")]
    elif os.environ.get("SOLPSTOP") and os.path.realpath(
            sys.executable).startswith(os.path.realpath(local) + os.sep):
        lines += ["The local SOLPS-ITER-specific Python installation is "
                  "incomplete:",
                  "  run install_python again; it adds the missing modules."]
    else:
        lines += ["Create the local SOLPS-ITER-specific Python installation, "
                  "which has all of them:",
                  "  1. run:  install_python   (also run by "
                  "install_dependencies)",
                  "     and answer y to \"Do you want to install a local "
                  "SOLPS-ITER-specific Python installation?\"",
                  "  2. close the shell, open a new one and source setup.csh "
                  "again."]
    lines.append("See the SOLPS-ITER manual, %s." % MANUAL)
    sys.stderr.write("\n".join(lines) + "\n")
    sys.exit(2)


def check(windows):
    """Re-exec under the SOLPS-ITER Python (reexec_with_session_python),
    then stop on any missing module."""
    reexec_with_session_python()
    found = problems(windows)
    if found:
        fail(found)


if __name__ == "__main__":
    # scripts/use_python_graphics: exit status 0 when the Python of this
    # session can run the Python graphics (argument windows: with windows,
    # the display not tested), else 1
    reexec_with_session_python()
    sys.exit(1 if problems("windows" in sys.argv[1:], display=False) else 0)
