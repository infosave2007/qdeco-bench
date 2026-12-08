"""Compatibility shim for legacy setuptools < 61 editable installs."""
from setuptools import find_packages, setup

setup(
    name="qdeco-bench",
    version="0.1.0",
    packages=find_packages(where="src"),
    package_dir={"": "src"},
    entry_points={"console_scripts": ["qdeco-bench=qdeco_bench.cli:main"]},
)
