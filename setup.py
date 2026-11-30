import shutil
import subprocess
from pathlib import Path

from Cython.Build import cythonize
from setuptools import Extension, setup
from setuptools.command.build_py import build_py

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


class BuildPy(build_py):
    """Build the FASTK binaries and bundle them into the package."""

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
        super().run()


setup(
    ext_modules=cythonize(extensions, compiler_directives={"language_level": 3}),
    cmdclass={"build_py": BuildPy},
)
