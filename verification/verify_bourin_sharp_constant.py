"""Exact checks for the Bourin constant proof. Requires Python 3 and SymPy."""

from random import Random

from sympy import I, Matrix, Rational, diag, eye


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def interpolate(x, left, right):
    left_x, left_y = left
    right_x, right_y = right
    return left_y + (right_y - left_y) * (x - left_x) / (right_x - left_x)


def envelope_certificate(pairs):
    """Compute envelope heights by enumerating spanning chords at each node."""
    knots = [(Rational(0), Rational(0))] + sorted(set(pairs))
    envelope = []
    for node, (x, f) in enumerate(knots):
        candidates = [f]
        for left in range(node + 1):
            for right in range(max(node, left + 1), len(knots)):
                candidates.append(interpolate(x, knots[left], knots[right]))
        height = max(candidates)
        require(f <= height <= 2 * f, "Concave-envelope comparison failed")
        envelope.append(height)

    slopes = [
        (top - bottom) / (knots[index + 1][0] - knots[index][0])
        for index, (bottom, top) in enumerate(zip(envelope, envelope[1:]))
    ] + [Rational(0)]
    weights = []
    for index in range(1, len(knots)):
        drop = slopes[index - 1] - slopes[index]
        require(drop >= 0, "Concavity failed")
        if drop:
            weights.append((knots[index][0], drop))

    for (x, _), height in zip(knots, envelope):
        require(sum(weight * min(x, s) for s, weight in weights) == height,
                "Truncated-linear expansion failed")
    return weights


def certify_weights(a, b):
    d = [a_i * b_i for a_i, b_i in zip(a, b)]
    pairs = [(d_i**2, a_i**2) for a_i, d_i in zip(a, d)]
    weights = envelope_certificate(pairs)
    # Use only rational values by writing (5) after multiplying on both sides
    # by H. No numerical square roots or optimizer are needed.
    value = {(s, j): s - s**2 / (s + x) for s, _ in weights
             for j, (x, _) in enumerate(pairs)}
    h = [sum(weight * value[s, i] for s, weight in weights)
         for i in range(len(pairs))]
    for i, (x, f) in enumerate(pairs):
        require(f / 2 <= h[i] <= 2 * f, "Similarity-weight comparison failed")
        for j in range(len(pairs)):
            # This is the coefficient of a single matrix unit of T.
            first = sum(weight * value[s, i] * value[s, j] / s
                        for s, weight in weights)
            second = sum(weight * value[s, i] * value[s, j] / (d[j] ** 2)
                         for s, weight in weights)
            require(first + second == h[i], "Compression identity failed")
            if i == j:
                require(0 <= first <= h[i] and 0 <= second <= h[i],
                        "Trace-contraction certificate failed")


def positive_definite(matrix):
    """Exact LDL elimination of a Hermitian matrix without square roots."""
    work = matrix.as_mutable()
    for pivot_index in range(work.rows):
        pivot = work[pivot_index, pivot_index].expand()
        if pivot <= 0:
            return False
        for row in range(pivot_index + 1, work.rows):
            for column in range(row, work.cols):
                change = work[row, pivot_index] * work[pivot_index, column] / pivot
                entry = (work[row, column] - change).expand()
                work[row, column] = entry
                work[column, row] = entry.conjugate()
    return True


def check_operator_norm(a, b, z):
    d = diag(*(a_i * b_i for a_i, b_i in zip(a, b)))
    left = diag(*a) * z * diag(*b)
    right = z * d
    left_gram = (left.H * left).applyfunc(lambda entry: entry.expand())
    right_gram = (right.H * right).applyfunc(lambda entry: entry.expand())
    right_endpoint = d * z
    require(right_gram == (right_endpoint * right_endpoint.H).applyfunc(
        lambda entry: entry.expand()), "Normality identity failed")
    if right_gram.is_zero_matrix:
        require(left_gram.is_zero_matrix, "Zero-input inequality failed")
        return

    identity = eye(z.rows)
    lower = max(right_gram[i, i] for i in range(z.rows))
    upper = right_gram.trace() + 1
    for _ in range(24):
        middle = (lower + upper) / 2
        if positive_definite(middle * identity - right_gram):
            upper = middle
        else:
            lower = middle
    # lower <= the largest eigenvalue of right_gram. This stronger test
    # certifies the desired inequality on every sampled instance.
    require(positive_definite(4 * lower * identity - left_gram),
            "Exact sampled operator-norm inequality failed")


def certified_staircases():
    for m in (2, 4, 8, 16, 32, 64):
        t = Rational(1, m)
        size = 2 * m
        a = [t ** (i // 2) for i in range(size)]
        b = [t ** ((i + 1) // 2) for i in range(size)]
        z = Matrix.zeros(size)
        for i in range(size - 1):
            z[i, i + 1] = z[i + 1, i] = t ** (-i)
        lower_shift = Matrix.zeros(size)
        for i in range(size - 1):
            lower_shift[i + 1, i] = 1
        require(z * diag(*(x * y for x, y in zip(a, b))) ==
                lower_shift + t * lower_shift.T, "Weighted shift failed")
        block = (diag(*a) * z * diag(*b))[1::2, ::2]
        image = block * Matrix.ones(m, 1)
        require(image.dot(image) == 4 * m - 3, "Sharpness vector failed")
    m = 64
    t = Rational(1, m)
    lower_squared = (4 - Rational(3, m)) / (1 + t) ** 2
    require(lower_squared > Rational(39, 20) ** 2, "Finite sharpness check failed")


def certify_polar_trace_bound(generator):
    """Use the determinant formula for the trace norm of a real 2-by-2 matrix."""
    rotations = [Matrix([[Rational(c, 5), -Rational(s, 5)],
                         [Rational(s, 5), Rational(c, 5)]])
                 for c, s in ((3, 4), (-4, 3), (-3, -4), (4, -3), (5, 0))]
    first = [diag(Rational(9, 25), Rational(12, 25)),
             diag(Rational(12, 25), Rational(16, 25))]
    second = [diag(Rational(12, 25), Rational(9, 25)),
              diag(Rational(16, 25), Rational(12, 25))]
    require(sum((w**2 for w in first + second), Matrix.zeros(2)) == eye(2),
            "Invalid test compression")

    count = 0
    for u in rotations:
        for v in rotations + [u.T]:
            seed = Matrix(2, 2, lambda _i, _j: generator.randrange(-4, 5))
            p = seed.T * seed
            f = sum((w * u * p * w for w in first), Matrix.zeros(2))
            f += sum((w * p * v * w for w in second), Matrix.zeros(2))
            nuclear_squared = (f.T * f).trace() + 2 * abs(f.det())
            estimate = p.trace() * (
                sum((w * u * p * u.T * w).trace() for w in first)
                + sum((w * v.T * p * v * w).trace() for w in second)
            )
            limit_squared = 1 if v == u.T else 2
            require(nuclear_squared <= estimate <= limit_squared * p.trace()**2,
                    "Shared-modulus trace bound failed")
            count += 1
    return count


def main():
    generator = Random(20261128)
    checked_weights = 0
    for size in (1, 2, 3, 4, 6, 10, 16):
        for index in range(12):
            # Include repeated weights and several scales of consecutive gaps.
            def random_weights():
                return sorted(Rational(generator.randrange(1, 6 + index * 7),
                                       generator.randrange(1, 12)) for _ in range(size))

            certify_weights(random_weights(), random_weights())
            checked_weights += 1
    print(f"PASS: {checked_weights} exact weight and compression certificates")

    checked_matrices = 0
    for size in (2, 3, 4, 5):
        for index in range(4):
            seed = Matrix(size, size, lambda _i, _j: generator.randrange(-3, 4))
            hermitian = seed + seed.T
            z = hermitian if index % 2 == 0 else hermitian + I * hermitian**2
            a = [Rational(i + index, 2) for i in range(size)]
            b = [Rational(i * i + (0 if index == 0 else 1), 3) for i in range(size)]
            check_operator_norm(a, b, z)
            checked_matrices += 1
    print(f"PASS: {checked_matrices} exact normal-matrix cases, including singular weights")

    checked_polar = certify_polar_trace_bound(generator)
    print(f"PASS: {checked_polar} exact shared-modulus trace bounds, including adjoint pairs")

    certified_staircases()
    print("PASS: 6 exact sharpness instances, including a certified ratio > 39/20")


if __name__ == "__main__":
    main()
