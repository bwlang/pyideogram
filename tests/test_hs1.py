"""
Tests for hs1 (T2T-CHM13v2.0) assembly support.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../src")))


# ---------------------------------------------------------------------------
# hs1 ideogram tests
# ---------------------------------------------------------------------------


def test_ideogramh_hs1_returns_ax():
    from pyideogram.ideogram import ideogramh

    fig, ax = plt.subplots(figsize=(10, 1))
    result = ideogramh("chr1", assembly="hs1", ax=ax)
    assert result is ax
    plt.close(fig)


def test_ideogramh_hs1_has_patches():
    from pyideogram.ideogram import ideogramh

    fig, ax = plt.subplots(figsize=(10, 1))
    ideogramh("chr1", assembly="hs1", ax=ax)
    assert len(ax.patches) > 0
    plt.close(fig)


def test_ideogramv_hs1_has_patches():
    from pyideogram.ideogram import ideogramv

    fig, ax = plt.subplots(figsize=(1, 10))
    ideogramv("chr1", assembly="hs1", ax=ax)
    assert len(ax.patches) > 0
    plt.close(fig)


def test_full_ideogram_hs1():
    from pyideogram.ideogram import full_ideogram

    fig = full_ideogram(assembly="hs1")
    assert fig is not None
    plt.close(fig)


# ---------------------------------------------------------------------------
# hs1 gene track tests
# ---------------------------------------------------------------------------


def test_genetrack_hs1_runs():
    from pyideogram.tracks import genetrack

    fig, ax = plt.subplots(figsize=(10, 2))
    genetrack("chr1:1000000-2000000", assembly="hs1", ax=ax)
    plt.close(fig)


def test_genetrack_hs1_cache_isolation():
    """
    Calling genetrack for hg38 and hs1 on the same chromosome must not
    share cache entries.
    """
    from pyideogram import tracks

    # Clear cache to start fresh
    tracks._ANNOTATION_BUILTIN_CACHE_.clear()

    fig1, ax1 = plt.subplots(figsize=(10, 2))
    genetrack = tracks.genetrack
    genetrack("chr1:1000000-2000000", assembly="hs1", ax=ax1)
    plt.close(fig1)

    assert ("chr1", "hs1") in tracks._ANNOTATION_BUILTIN_CACHE_
    assert ("chr1", "hg38") not in tracks._ANNOTATION_BUILTIN_CACHE_


# ---------------------------------------------------------------------------
# Regression: hg38 still works
# ---------------------------------------------------------------------------


def test_ideogramh_hg38_regression():
    """Existing hg38 behavior must be unchanged (no assembly arg needed)."""
    from pyideogram.ideogram import ideogramh

    fig, ax = plt.subplots(figsize=(10, 1))
    result = ideogramh("chr1", ax=ax)
    assert result is ax
    assert len(ax.patches) > 0
    plt.close(fig)


def test_ideogramh_hg38_explicit_assembly():
    """Passing assembly='hg38' explicitly must behave identically to default."""
    from pyideogram.ideogram import ideogramh

    fig1, ax1 = plt.subplots(figsize=(10, 1))
    ideogramh("chr1", ax=ax1)
    patches_default = len(ax1.patches)
    plt.close(fig1)

    fig2, ax2 = plt.subplots(figsize=(10, 1))
    ideogramh("chr1", assembly="hg38", ax=ax2)
    patches_explicit = len(ax2.patches)
    plt.close(fig2)

    assert patches_default == patches_explicit


def test_genetrack_hg38_regression():
    """Existing genetrack hg38 behavior must be unchanged."""
    from pyideogram.tracks import genetrack

    fig, ax = plt.subplots(figsize=(10, 2))
    genetrack("chr1:1000000-2000000", ax=ax)
    plt.close(fig)


def test_genetrack_hg38_explicit_assembly():
    """Passing assembly='hg38' explicitly to genetrack must work."""
    from pyideogram.tracks import genetrack

    fig, ax = plt.subplots(figsize=(10, 2))
    genetrack("chr1:1000000-2000000", assembly="hg38", ax=ax)
    plt.close(fig)
