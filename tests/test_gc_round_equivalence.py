"""The proof AND the disproof for the hybrid Stage A rounding in `repair.py`.

`recompute_gc_for_contig` rounds vectorised and then redoes, with CPython semantics, only
the fragments where a 1e-5 Stage A disagreement could have crossed the Stage B `rint`
boundary. This file exists to stop the next person replacing that with a plain
`numpy.round(q, 5)`, which is ~16x faster and silently wrong.

Three tests, and the third is the one that matters:

  1. the shipped function reproduces the CPython reference EXACTLY on an adversarial set;
  2. it also reproduces it on the ``q = n / L`` rational lattice, where ties are dense;
  3. the NAIVE version DISAGREES with the reference on that same adversarial set.

Test 3 is a mutation check on tests 1 and 2. Without it, tests 1 and 2 could pass simply
because the adversarial set contains no ties -- a test that cannot fail is arithmetic
wearing the costume of evidence. Test 3 fails if the adversarial set ever stops being
adversarial, which is exactly when tests 1 and 2 stop meaning anything.
"""

import numpy
import pytest

from fragments_h5.repair import recompute_gc_for_contig


# --------------------------------------------------------------------------
# The reference: Stage A exactly as it was before the hybrid, a per-fragment
# CPython round(x, 5). Slow on purpose. This is the definition of correct.
# --------------------------------------------------------------------------
def recompute_gc_reference(starts, lengths, cumsum):
    n = len(starts)
    gc_u8 = numpy.full(n, 255, dtype=numpy.uint8)
    stops = starts.astype(numpy.int64) + lengths.astype(numpy.int64)
    valid_idx = numpy.where(lengths > 0)[0]
    if len(valid_idx) == 0:
        return gc_u8
    nums = cumsum[stops[valid_idx]] - cumsum[starts[valid_idx]]
    q = nums / lengths[valid_idx].astype(numpy.float64)
    q5 = numpy.empty(len(valid_idx), dtype=numpy.float64)
    for i in range(len(valid_idx)):
        q5[i] = round(float(q[i]), 5)
    gc_u8[valid_idx] = numpy.rint(q5 * 254.0).astype(numpy.uint8)
    return gc_u8


def recompute_gc_naive(starts, lengths, cumsum):
    """The tempting, wrong version. Only ever called by the disproof test."""
    n = len(starts)
    gc_u8 = numpy.full(n, 255, dtype=numpy.uint8)
    stops = starts.astype(numpy.int64) + lengths.astype(numpy.int64)
    valid_idx = numpy.where(lengths > 0)[0]
    if len(valid_idx) == 0:
        return gc_u8
    nums = cumsum[stops[valid_idx]] - cumsum[starts[valid_idx]]
    q = nums / lengths[valid_idx].astype(numpy.float64)
    gc_u8[valid_idx] = numpy.rint(numpy.round(q, 5) * 254.0).astype(numpy.uint8)
    return gc_u8


# --------------------------------------------------------------------------
# Fixture construction
# --------------------------------------------------------------------------
def build_contig(pairs):
    """Build (starts, lengths, cumsum) realising each (gc_count, length) in `pairs`.

    Fragments are laid end to end. Within a fragment the first `gc_count` bases are G/C
    and the rest are not, so `cumsum[stop] - cumsum[start]` is exactly `gc_count` and
    `q` is exactly `gc_count / length`.
    """
    indicator = []
    starts, lengths = [], []
    pos = 0
    for gc_count, length in pairs:
        assert 0 <= gc_count <= length
        indicator.extend([1] * gc_count + [0] * (length - gc_count))
        starts.append(pos)
        lengths.append(length)
        pos += length
    cumsum = numpy.concatenate(
        [numpy.zeros(1, dtype=numpy.int64),
         numpy.cumsum(numpy.asarray(indicator, dtype=numpy.int64))]
    )
    return (numpy.asarray(starts, dtype=numpy.int64),
            numpy.asarray(lengths, dtype=numpy.int64),
            cumsum)


# Lengths that actually produce a DIFFERENT STORED BYTE between CPython and numpy
# rounding. Established by exhaustive search over every q = n/L for L in 1..65535
# (`search_nl_ties_full.py`): the smallest such L is 1600, and the count grows with the
# length ceiling -- 17 by L=8192, 34 by L=16384, 120 by L=49152.
#
# NOTE FOR ANYONE SHRINKING THIS LIST. An earlier version of this fixture used powers of
# two up to 1024 and found ZERO byte disagreements, which made the equivalence tests
# vacuous without making them fail. L <= 1024 cannot exercise this code path at all.
# Fragments this long are real: one lupus-tree BTD-15 library holds 286 chrM fragments
# >= 1600 bp (max 16,484) and 42 on chr21 (max 60,257).
_BYTE_FLIPPING_LENGTHS = (1600, 3200, 4800, 6400, 8000, 9600, 11200)


def _tie_counts(length):
    """GC counts n for which q = n/length is an exact 5th-decimal tie.

    q * 1e5 = n * 100000 / length is a half-integer exactly when length divides
    200000 * n with an odd quotient.
    """
    n = numpy.arange(length + 1, dtype=numpy.int64)
    prod = 200000 * n
    return n[((prod % length) == 0) & (((prod // length) % 2) == 1)]


def adversarial_pairs():
    """(gc_count, length) pairs aimed at the joint event.

    The byte is ``rint(q5 * 254)``. Representable q5 values are multiples of 1e-5, so
    ``q5 * 254`` lies on a lattice of spacing 0.00254, which does land within 0.00254 of a
    half-integer for some k. Restricting to exact ties at lengths known to flip a byte
    keeps the fixture small and maximally adversarial.
    """
    pairs = []
    for length in _BYTE_FLIPPING_LENGTHS:
        for gc_count in _tie_counts(length):
            pairs.append((int(gc_count), length))
    return pairs


def rational_lattice_pairs(max_len=256):
    return [(n, L) for L in range(1, max_len + 1) for n in range(L + 1)]


# --------------------------------------------------------------------------
# 1 + 2: the proof
# --------------------------------------------------------------------------
def test_hybrid_matches_cpython_reference_on_adversarial_ties():
    starts, lengths, cumsum = build_contig(adversarial_pairs())
    numpy.testing.assert_array_equal(
        recompute_gc_for_contig(starts, lengths, cumsum),
        recompute_gc_reference(starts, lengths, cumsum),
    )


def test_hybrid_matches_cpython_reference_on_rational_lattice():
    starts, lengths, cumsum = build_contig(rational_lattice_pairs())
    numpy.testing.assert_array_equal(
        recompute_gc_for_contig(starts, lengths, cumsum),
        recompute_gc_reference(starts, lengths, cumsum),
    )


# --------------------------------------------------------------------------
# 3: the disproof, and the mutation check on tests 1 and 2
# --------------------------------------------------------------------------
def test_naive_numpy_round_is_not_equivalent():
    """If this ever passes, the adversarial set has stopped being adversarial.

    A green test 1 then proves nothing, because there would be no tie for the hybrid to
    get right. Treat a pass here as a BROKEN FIXTURE, not as good news about numpy.
    """
    starts, lengths, cumsum = build_contig(adversarial_pairs())
    reference = recompute_gc_reference(starts, lengths, cumsum)
    naive = recompute_gc_naive(starts, lengths, cumsum)
    n_diff = int(numpy.count_nonzero(naive != reference))
    assert n_diff > 0, (
        "numpy.round now agrees with CPython round on every adversarial tie in this "
        "fixture. The fixture no longer exercises the boundary, so the equivalence "
        "tests above have become vacuous. Rebuild the fixture before trusting them."
    )


def test_at_risk_set_is_a_small_fraction():
    """The hybrid is only worth having if the slow path stays small.

    Not a correctness test -- correctness is bounded by the inequality. This guards the
    performance claim, so that a future change widening the margin to "be safe" cannot
    quietly restore the per-fragment loop for everything.
    """
    rng = numpy.random.default_rng(20261230)
    pairs = [(int(rng.integers(0, L + 1)), int(L))
             for L in rng.integers(40, 400, size=20000)]
    starts, lengths, cumsum = build_contig(pairs)

    nums = cumsum[starts + lengths] - cumsum[starts]
    q = nums / lengths.astype(numpy.float64)
    scaled = numpy.round(q, 5) * 254.0
    dist = numpy.abs(scaled - numpy.floor(scaled) - 0.5)
    from fragments_h5.repair import _STAGE_A_MARGIN

    frac = numpy.count_nonzero(dist <= _STAGE_A_MARGIN) / len(q)
    assert frac < 0.05, f"at-risk fraction {frac:.4f} is too large for the hybrid to pay"


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
