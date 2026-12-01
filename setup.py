"""Build the ``well19937c._well19937c`` C extension.

On POSIX, setuptools drives the platform compiler, which already supplies the
right flags (``-fPIC`` on Linux, ``-bundle -undefined dynamic_lookup`` on
macOS).

On Windows, setuptools defaults to MSVC, which cannot compile the generated
``ln_mant_table.h`` (it uses C99 hexadecimal float literals). When a
GCC-compatible compiler is on ``PATH`` the extension is therefore built by
invoking it directly.

Set ``WELL19937C_DEFAULT_COMPILER=1`` to always use setuptools' compiler.
"""

import os
import shutil
import subprocess
import sys
import sysconfig

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext

SOURCES = ["src/well19937c/_well19937c.c"]

#: Flags for the direct-compile path. ``-ffp-contract=off`` is required:
#: contracting a*b+c into an FMA would change the IEEE rounding and break the
#: bit-exact match with the Java implementation.
COMPILE_FLAGS = ["-O3", "-fno-math-errno", "-ffp-contract=off", "-fPIC"]

#: On POSIX setuptools adds the platform flags (``-fPIC``, ``-bundle`` on macOS),
#: but it does not disable floating-point contraction. Apple Silicon contracts
#: ``a*b+c`` into an FMA by default, which changes the rounding and would break
#: the bit-exact match, so the flag is passed explicitly there too.
POSIX_EXTRA_COMPILE_ARGS = ["-O3", "-fno-math-errno", "-ffp-contract=off"]


def find_c_compiler():
    """Return the first GCC-compatible compiler on PATH, or None."""
    for name in ("gcc", "clang", "cc"):
        path = shutil.which(name)
        if path:
            return path
    return None


class BuildExt(build_ext):
    """Invoke gcc directly on Windows, defer to setuptools everywhere else."""

    def build_extensions(self):
        compiler = find_c_compiler()
        force_default = os.environ.get("WELL19937C_DEFAULT_COMPILER")

        if compiler and not force_default and sys.platform == "win32":
            for extension in self.extensions:
                self._build_with_gcc(compiler, extension)
        else:
            super().build_extensions()

    def _build_with_gcc(self, compiler, extension):
        output = self.get_ext_fullpath(extension.name)
        directory = os.path.dirname(output)
        if directory:
            os.makedirs(directory, exist_ok=True)

        command = [compiler, "-shared"] + COMPILE_FLAGS
        command.append("-I" + sysconfig.get_paths()["include"])
        for include_dir in extension.include_dirs or []:
            command.append("-I" + include_dir)
        command.extend(extension.sources)
        command += ["-o", output]

        if sys.platform == "win32":
            command += [
                "-L" + os.path.join(sys.base_prefix, "libs"),
                "-lpython%d%d" % sys.version_info[:2],
                "-static-libgcc",
            ]
        else:  # pragma: no cover - not reached on POSIX
            command += ["-lm"]

        self.announce("building %s with %s" % (extension.name, compiler), level=2)
        subprocess.check_call(command)


setup(
    ext_modules=[
        Extension(
            "well19937c._well19937c",
            sources=SOURCES,
            include_dirs=["src/well19937c"],
            extra_compile_args=(
                [] if sys.platform == "win32" else POSIX_EXTRA_COMPILE_ARGS
            ),
        )
    ],
    cmdclass={"build_ext": BuildExt},
)
