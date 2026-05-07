from setuptools import setup, find_packages
from setuptools.command.build_py import build_py
from wheel.bdist_wheel import bdist_wheel
import compileall
import os
import sys
import shutil


class BuildPyc(build_py):
    """Custom build step: compile .py to .pyc, then remove .py source."""

    def run(self):
        super().run()

        for package_dir in self.build_lib, :
            compileall.compile_dir(package_dir, force=True, quiet=1)

        for root, dirs, files in os.walk(self.build_lib):
            if "__pycache__" in root:
                parent = os.path.dirname(root)
                for f in files:
                    if f.endswith(".pyc"):
                        new_name = f.split(".")[0] + ".pyc"
                        shutil.move(
                            os.path.join(root, f),
                            os.path.join(parent, new_name),
                        )
                shutil.rmtree(root)

        for root, dirs, files in os.walk(self.build_lib):
            for f in files:
                if f.endswith(".py"):
                    os.remove(os.path.join(root, f))


class TaggedWheel(bdist_wheel):
    """Force wheel tag to match current Python version."""

    def get_tag(self):
        impl = f"cp{sys.version_info.major}{sys.version_info.minor}"
        return impl, "none", "any"


setup(
    package_dir={"": "src"},
    packages=find_packages(where="src"),
    cmdclass={
        "build_py": BuildPyc,
        "bdist_wheel": TaggedWheel,
    },
)