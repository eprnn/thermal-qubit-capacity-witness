"""Certify finite-block coherent information for the thermal qubit channel."""

import argparse
from itertools import product
from math import comb
import sys

from flint import acb, acb_mat, arb, ctx, fmpq


GAMMA = fmpq(49, 100)
BATH = fmpq(1, 100)
EQUAL_WEIGHTS = (fmpq(1, 2), fmpq(1, 2))
COMPANION_WEIGHTS = (fmpq(1, 4), fmpq(3, 4))
COMPANION_EXCITATION = fmpq(3, 4)


class VerificationError(Exception):
    """The available enclosures did not certify the requested check."""


def require(condition, message):
    if not condition:
        raise VerificationError(message)


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def identity(size):
    return acb_mat(size, size, [int(i == j) for i in range(size) for j in range(size)])


def tensor(left, right):
    """Kronecker product in lexicographic computational-basis order."""
    return acb_mat([
        [left[i, j] * right[a, b]
         for j in range(left.ncols()) for b in range(right.ncols())]
        for i in range(left.nrows()) for a in range(right.nrows())
    ])


def tensor_power(matrix, degree):
    result = acb_mat([[1]])
    for _ in range(degree):
        result = tensor(result, matrix)
    return result


def mirror_vectors(excitation):
    ground = arb(1 - excitation).sqrt()
    excited = arb(excitation).sqrt()
    return acb_mat([[ground], [excited]]), acb_mat([[ground], [-excited]])


def published_vectors():
    """Normalize the exact printed decimals in arXiv:2508.09978, (5.39)–(5.40)."""
    components = ((2960, -2620, 9186), (-2971, 2634, 9178))
    vectors = []
    for real, imag, excited in components:
        a, b, c = (fmpq(x, 10000) for x in (real, imag, excited))
        norm = arb(a * a + b * b + c * c).sqrt()
        vectors.append(acb_mat([[acb(arb(a), arb(b))], [arb(c)]]) / norm)
    return tuple(vectors)


def adjoint(matrix):
    return matrix.conjugate().transpose()


def channel(matrix):
    """Apply the GAD channel to any 2-by-2 matrix in the computational basis."""
    up = arb(GAMMA * BATH)
    down = arb(GAMMA * (1 - BATH))
    coherence = arb(1 - GAMMA).sqrt()
    return acb_mat([
        [(1 - up) * matrix[0, 0] + down * matrix[1, 1], coherence * matrix[0, 1]],
        [coherence * matrix[1, 0], up * matrix[0, 0] + (1 - down) * matrix[1, 1]],
    ])


def symmetric_power(matrix, degree):
    """Compress a tensor power to normalized Dicke states by Hamming weight."""
    binomials = [comb(degree, weight) for weight in range(degree + 1)]
    power_00, power_01, power_10, power_11 = (
        [matrix[i, j] ** power for power in range(degree + 1)]
        for i, j in product(range(2), repeat=2)
    )
    block = acb_mat(degree + 1, degree + 1)
    for row in range(degree + 1):
        for col in range(degree + 1):
            # For a fixed row string, shared counts positions with a 1 in both strings.
            entry = acb(0)
            for shared in range(max(0, row + col - degree), min(row, col) + 1):
                count = comb(row, shared) * comb(degree - row, col - shared)
                entry += (count * power_00[degree - row - col + shared]
                          * power_01[col - shared] * power_10[row - shared] * power_11[shared])
            block[row, col] = entry * arb(fmpq(binomials[row], binomials[col])).sqrt()
    return block


def schur_block(matrix, uses, pairs):
    degree = uses - 2 * pairs
    determinant = matrix[0, 0] * matrix[1, 1] - matrix[0, 1] * matrix[1, 0]
    return determinant ** pairs * symmetric_power(matrix, degree)


def reference_marginal(joint):
    """Trace out the receiver in the basis R tensor B."""
    size = joint.nrows() // 2
    return acb_mat([
        [sum(joint[i * size + b, j * size + b] for b in range(size)) for j in range(2)]
        for i in range(2)
    ])


def receiver_marginal(joint):
    """Trace out the two-dimensional reference in the basis R tensor B."""
    size = joint.nrows() // 2
    return acb_mat([[joint[i, j] + joint[i + size, j + size]
                     for j in range(size)] for i in range(size)])


def output_blocks(uses, vectors, weights):
    v_plus, v_minus = vectors
    m_plus = channel(v_plus * adjoint(v_plus))
    m_minus = channel(v_minus * adjoint(v_minus))
    m_cross = channel(v_plus * adjoint(v_minus))
    weights = [arb(weight) for weight in weights]
    cross_weight = (weights[0] * weights[1]).sqrt()
    for pairs in range(uses // 2 + 1):
        previous = comb(uses, pairs - 1) if pairs else 0
        multiplicity = comb(uses, pairs) - previous
        plus = weights[0] * schur_block(m_plus, uses, pairs)
        minus = weights[1] * schur_block(m_minus, uses, pairs)
        cross = cross_weight * schur_block(m_cross, uses, pairs)
        pieces = ((plus, cross), (adjoint(cross), minus))
        size = uses - 2 * pairs + 1
        joint = acb_mat([
            [pieces[i][j][a, b] for j in range(2) for b in range(size)]
            for i in range(2) for a in range(size)
        ])
        yield pairs, multiplicity, plus + minus, joint


def spectrum(matrix, label):
    """Isolate all eigenvalues of a Hermitian block with certified balls."""
    require(matrix.overlaps(adjoint(matrix)), f"{label} failed the Hermitian check")
    try:
        roots = matrix.eig(algorithm="rump")
    except ValueError as error:
        raise VerificationError(f"{label} eigenvalue isolation failed: {error}") from error

    require(len(roots) == matrix.nrows(), f"{label} has an incomplete spectrum")
    values = []
    for root in roots:
        value = root.real
        require(root.imag.is_finite() and root.imag.contains(0),
                f"{label} has an eigenvalue enclosure excluding the real axis")
        require(value.is_finite() and value > 0 and value < 1,
                f"{label} has an eigenvalue enclosure outside the open interval (0, 1)")
        values.append(value)
    values.sort(key=lambda value: value.mid())
    require(all(left < right for left, right in zip(values, values[1:])),
            f"{label} has overlapping real eigenvalue enclosures")
    require(acb(sum(values)).overlaps(trace(matrix)), f"{label} failed the spectral trace check")
    return values


def entropy(weighted_spectrum):
    # Multiplicity counts copies of each full block, which stays unnormalized.
    return -sum(mult * value * value.log() for mult, value in weighted_spectrum) / arb(2).log()


def evaluate(uses, vectors, weights):
    require(sum(weights) == 1 and all(weight > 0 for weight in weights),
            f"k={uses} weights are not normalized and positive")
    require(all((adjoint(vector) * vector)[0, 0].contains(1) for vector in vectors),
            f"k={uses} code vector norms exclude 1")
    receiver_dimension = joint_dimension = 0
    receiver_spectrum, joint_spectrum = [], []
    receiver_trace = joint_trace = acb(0)
    reference = acb_mat(2, 2)

    for pairs, multiplicity, receiver, joint in output_blocks(uses, vectors, weights):
        size = uses - 2 * pairs + 1
        label = f"k={uses}, r={pairs}"
        require(multiplicity > 0 and receiver.nrows() == receiver.ncols() == size
                and joint.nrows() == joint.ncols() == 2 * size,
                f"{label} has an invalid dimension or multiplicity")
        require(receiver.overlaps(receiver_marginal(joint)),
                f"{label} failed the partial trace over R")
        receiver_spectrum.extend((multiplicity, value)
                                 for value in spectrum(receiver, f"{label} B"))
        joint_spectrum.extend((multiplicity, value)
                              for value in spectrum(joint, f"{label} RB"))
        receiver_dimension += multiplicity * receiver.nrows()
        joint_dimension += multiplicity * joint.nrows()
        receiver_trace += multiplicity * trace(receiver)
        joint_trace += multiplicity * trace(joint)
        reference += multiplicity * reference_marginal(joint)

    require(receiver_dimension == 2 ** uses and joint_dimension == 2 ** (uses + 1),
            f"k={uses} failed the multiplicity-weighted dimension check")
    for label, values, dimension, matrix_trace in [
        ("B", receiver_spectrum, receiver_dimension, receiver_trace),
        ("RB", joint_spectrum, joint_dimension, joint_trace),
    ]:
        require(sum(multiplicity for multiplicity, _ in values) == dimension,
                f"k={uses} {label} failed the multiplicity-weighted eigenvalue count")
        require(matrix_trace.contains(1), f"k={uses} {label} matrix trace excludes 1")
        require(sum(multiplicity * value for multiplicity, value in values).contains(1),
                f"k={uses} {label} spectral trace excludes 1")

    overlap = (adjoint(vectors[1]) * vectors[0])[0, 0]
    off_diagonal = arb(weights[0] * weights[1]).sqrt() * overlap ** uses
    expected_reference = acb_mat([[arb(weights[0]), off_diagonal],
                                  [off_diagonal.conjugate(), arb(weights[1])]])
    require(reference.overlaps(expected_reference), f"k={uses} failed the reference marginal")

    return entropy(receiver_spectrum), entropy(joint_spectrum), receiver_spectrum, joint_spectrum


def check_basis():
    """Compare explicit Dicke projections and the two-qubit singlet sector."""
    # A nonsymmetric matrix also tests the row/column and transpose conventions.
    matrix = acb_mat([[2, -3], [5, 7]])
    for degree in (0, 1, 2, 3):
        size = 2 ** degree
        dicke = acb_mat([
            [1 / arb(comb(degree, weight)).sqrt() if word.bit_count() == weight else arb(0)
             for weight in range(degree + 1)]
            for word in range(size)
        ])
        require((dicke.transpose() * dicke).contains(identity(degree + 1)),
                f"degree={degree} Dicke basis is not orthonormal")
        dense = tensor_power(matrix, degree)
        require((dicke.transpose() * dense * dicke).overlaps(symmetric_power(matrix, degree)),
                f"degree={degree} Dicke projection mismatch")
        if degree == 2:
            singlet = acb_mat([[0], [1], [-1], [0]]) / arb(2).sqrt()
            require((singlet.transpose() * singlet).contains(identity(1))
                    and (dicke.transpose() * singlet).contains(acb_mat(3, 1)),
                    "the singlet does not complete the two-qubit Dicke basis")
            require((singlet.transpose() * dense * singlet).overlaps(schur_block(matrix, 2, 1))
                    and (dicke.transpose() * dense * singlet).contains(acb_mat(3, 1))
                    and (singlet.transpose() * dense * dicke).contains(acb_mat(1, 3)),
                    "two-qubit singlet sector mismatch")


def check_direct(vectors, weights):
    """Build the output from Kraus strings on two qubits and compare spectra."""
    survival = arb(1 - GAMMA).sqrt()
    ground = arb(1 - BATH).sqrt()
    excited = arb(BATH).sqrt()
    kraus = (
        acb_mat([[ground, 0], [0, ground * survival]]),
        acb_mat([[0, arb(GAMMA * (1 - BATH)).sqrt()], [0, 0]]),
        acb_mat([[excited * survival, 0], [0, excited]]),
        acb_mat([[0, 0], [arb(GAMMA * BATH).sqrt(), 0]]),
    )
    require(sum((op.transpose() * op for op in kraus), acb_mat(2, 2)).contains(identity(2)),
            "Kraus completeness check failed")

    for i, j in product(range(2), repeat=2):
        matrix = vectors[i] * adjoint(vectors[j])
        direct = sum((op * matrix * op.transpose() for op in kraus), acb_mat(2, 2))
        require(direct.overlaps(channel(matrix)), "one-use Kraus and entrywise channels disagree")

    psi = sum((arb(weights[i]).sqrt()
               * tensor(acb_mat([[int(i == 0)], [int(i == 1)]]), tensor_power(vectors[i], 2))
               for i in range(2)), acb_mat(8, 1))
    require((adjoint(psi) * psi).contains(identity(1)), "purification norm excludes 1")
    joint = acb_mat(8, 8)
    for first, second in product(kraus, repeat=2):
        branch = tensor(identity(2), tensor(first, second)) * psi
        joint += branch * adjoint(branch)
    receiver = receiver_marginal(joint)
    schur_receiver, schur_joint, receiver_values, joint_values = evaluate(2, vectors, weights)
    for label, matrix, schur_values, schur_entropy in [
        ("B", receiver, receiver_values, schur_receiver),
        ("RB", joint, joint_values, schur_joint),
    ]:
        dense = spectrum(matrix, f"direct k=2 {label}")
        expanded = [value for multiplicity, value in schur_values for _ in range(multiplicity)]
        expanded.sort(key=lambda value: value.mid())
        require(len(dense) == len(expanded)
                and all(left.overlaps(right) for left, right in zip(dense, expanded)),
                f"direct k=2 {label} spectrum disagrees with Schur")
        require(entropy((1, value) for value in dense).overlaps(schur_entropy),
                f"direct k=2 {label} entropy disagrees with Schur")


def certify(label, uses, vectors, weights, lower, upper):
    receiver, joint, receiver_values, joint_values = evaluate(uses, vectors, weights)
    rate = (receiver - joint) / uses
    require(rate.is_finite() and rate > 0, f"{label} rate does not certify positivity")
    require(rate > arb(lower) and rate < arb(upper),
            f"{label} rate does not certify the displayed decimal bounds")
    print(f"{label} ({uses} uses)")
    for name, values in (("B", receiver_values), ("RB", joint_values)):
        count = sum(multiplicity for multiplicity, _ in values)
        print(f"  {name}: {len(values)} block eigenvalue balls covering {count} eigenvalues")
    print("  Both matrix and spectral traces enclose 1.")
    print(f"  Ic/{uses} = {rate.str(34)} bits/use")
    print(f"  Certified {lower} < Ic/{uses} < {upper} bits/use.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=384, help="FLINT working precision (default 384)")
    parser.add_argument("--case", default="all",
                        choices=("all", "mirror-29", "mirror-16", "published-25"))
    args = parser.parse_args()
    if args.bits < 2:
        parser.error("--bits must be at least 2")
    ctx.prec = args.bits

    cases = (
        ("mirror-29", "Exploratory mirror witness", 29,
         lambda: mirror_vectors(fmpq(22, 25)), EQUAL_WEIGHTS, "3.42358497561649e-6", "3.42358497561650e-6"),
        ("mirror-16", "Registered mirror companion", 16,
         lambda: mirror_vectors(COMPANION_EXCITATION), COMPANION_WEIGHTS,
         "3.88913436535898e-7", "3.88913436535899e-7"),
        ("published-25", "Bhalerao–Leditzky printed pair, normalized", 25,
         published_vectors, EQUAL_WEIGHTS, "2.83070412906070e-6", "2.83070412906071e-6"),
    )
    try:
        check_basis()
        check_direct(mirror_vectors(COMPANION_EXCITATION), COMPANION_WEIGHTS)
        check_direct(published_vectors(), EQUAL_WEIGHTS)
        print(f"Basis and direct two-use Kraus checks passed at {args.bits} bits.")
        for name, label, uses, vectors, weights, lower, upper in cases:
            if args.case in ("all", name):
                certify(label, uses, vectors(), weights, lower, upper)
    except VerificationError as error:
        print(f"Verification failed at {args.bits} bits: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
