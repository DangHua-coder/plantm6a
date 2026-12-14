"""Fallback setup.py for environments that don't support pyproject.toml.

Modern builds use pyproject.toml. This file exists for compatibility with
older pip versions (< 21.3) and tools that call setup.py directly.
"""
from setuptools import find_packages, setup

with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()

setup(
    name="plantm6a",
    version="1.0.0",
    author="DangHua",
    description="A toolkit for plant m6A RNA modification analysis",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/DangHua-coder/plantm6a",
    project_urls={
        "Repository": "https://github.com/DangHua-coder/plantm6a",
        "Issues": "https://github.com/DangHua-coder/plantm6a/issues",
    },
    packages=find_packages(),
    classifiers=[
        "Development Status :: 5 - Production/Stable",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
    ],
    python_requires=">=3.8",
    install_requires=[
        "numpy>=1.21.0",
        "pandas>=1.3.0",
    ],
    extras_require={
        # per-feature extras: install only what you use
        "stats": [],
        "motif": ["pysam>=0.19.0"],
        "annotate": ["pysam>=0.19.0"],
        "batch": ["pyyaml>=5.4"],
        "metagene": [
            "matplotlib>=3.5.0",
            "scipy>=1.7.0",
        ],
        "ejc": ["matplotlib>=3.5.0"],
        "diff": [
            "matplotlib>=3.5.0",
            "scipy>=1.7.0",
            "seaborn>=0.11.0",
            "intervaltree>=3.1.0",
        ],
        "convert": [],
        "conservation": ["parasail>=1.3.0"],
        "orthology": ["pyyaml>=5.4"],
        "visualization": [
            "matplotlib>=3.5.0",
            "scipy>=1.7.0",
            "seaborn>=0.11.0",
            "scikit-learn>=1.0.0",
            "intervaltree>=3.1.0",
        ],
        "full": [
            "pysam>=0.19.0",
            "pyyaml>=5.4",
            "parasail>=1.3.0",
            "matplotlib>=3.5.0",
            "scipy>=1.7.0",
            "seaborn>=0.11.0",
            "scikit-learn>=1.0.0",
            "intervaltree>=3.1.0",
        ],
        "dev": ["pytest>=7.0.0", "pytest-cov"],
    },
    entry_points={
        "console_scripts": [
            "plantm6a=plantm6a.cli:main",
        ],
    },
)
