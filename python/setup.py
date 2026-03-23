from setuptools import setup, find_packages
setup(
    name="polyvar",
    version="0.3.0",
    description="PolyVAR: Adaptive Genome-Wide Variance QTL Detection",
    author="Kushal K. Dey",
    license="MIT",
    packages=find_packages(),
    python_requires=">=3.9",
    install_requires=[
        "numpy>=1.23",
        "scipy>=1.10",
        "pandas>=1.5",
    ],
    extras_require={
        "scan": ["pgenlib>=0.9"],
        "dev":  ["pytest", "pytest-cov"],
    },
)
