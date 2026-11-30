import shutil
import subprocess
from pathlib import Path

from Cython.Build import cythonize
from setuptools import Command, Extension, setup
from setuptools.command.build import build

FASTK_BINARIES = ("FastK", "Fastrm", "Logex")

extensions = [
    Extension(
        "pyfastk._fastk",
        sources=["src/pyfastk/_fastk.pyx", "FASTK/libfastk.c"],
        include_dirs=["FASTK"],
        extra_compile_args=["-fno-strict-aliasing"],
        libraries=["m", "z"],
    )
]


class BuildFastK(Command):
    """Build the FASTK binaries and copy them into src/pyfastk/bin."""

    description = "build the bundled FASTK binaries"
    user_options = []

    def initialize_options(self):
        pass

    def finalize_options(self):
        pass

    def run(self):
        work = Path("build") / "fastk"
        shutil.rmtree(work, ignore_errors=True)
        shutil.copytree(Path("FASTK"), work, ignore=shutil.ignore_patterns(".git"))
        subprocess.run(["make", "-C", str(work), "deflate.lib", "libhts.a"], check=True)
        subprocess.run(["make", "-C", str(work), *FASTK_BINARIES], check=True)

        bin_dir = Path("src/pyfastk/bin")
        shutil.rmtree(bin_dir, ignore_errors=True)
        bin_dir.mkdir(parents=True)
        for name in FASTK_BINARIES:
            shutil.copy2(work / name, bin_dir / name)


class Build(build):
    # Runs before build_py, which copies bin/ into the package as package data.
    # Commands run from build_py are silently skipped on editable installs when they fail.
    sub_commands = [("build_fastk", None), *build.sub_commands]


setup(
    ext_modules=cythonize(extensions, compiler_directives={"language_level": 3}),
    cmdclass={"build": Build, "build_fastk": BuildFastK},
)
