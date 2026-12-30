#!/usr/bin/env python3
"""Deterministic finite checks for the entropy bounds. Python 3.8+, standard library.

No eigenfunctions are simulated. No finite check here proves a semiclassical
estimate, a projection theorem, measure rigidity, a limiting argument or QUE.
Run with python3 -I -B verify.py. The process fails on a false check even under -O.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def det(a, b):
    return a[0]*b[1] - a[1]*b[0]


def mul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def div(a, b):
    d = dot(b, b)
    return tuple(F(v, d) for v in mul(a, (b[0], -b[1])))


def matvec(matrix, x):
    return tuple(dot(row, x) for row in matrix)


def hessian(z):
    d = dot(z, z)
    return tuple(tuple(F(2*a*b - d*(i == j), d*d)
                       for j, b in enumerate(z)) for i, a in enumerate(z))


def check_codes():
    # A zero-probability word is still priced. Powers of J pay for splits.
    probs = [F(0), F(1, 6), F(1, 3), F(1, 2)]
    q = [(p + F(1, len(probs))) / 2 for p in probs]
    branches = (1, 3, 3, 9)
    require(min(q) > 0 and sum(q) == 1, "normalized code")
    tested = 0
    for n in range(1, 7):
        counts = {}
        for words in product(range(4), repeat=n):
            b = prod(branches[j] for j in words)
            price = F(b, 1) / prod(q[j] for j in words)
            counts[price] = counts.get(price, 0) + b
        require(sum(F(v, 1)/p for p, v in counts.items()) == 1, "Kraft sum")
        running = 0
        for p in sorted(counts):
            running += counts[p]
            require(running <= p, "price-sublevel counting bound")
            tested += 1
    # Discrete offset averaging, with both reading directions.
    for m in range(1, 10):
        for length in range(1, 23):
            a = [F((7*i + length) % 11, 13) for i in range(length)]
            for order in (a, list(reversed(a))):
                costs = [m * sum(order[start:length-m+1:m])
                         if length >= m else 0 for start in range(m)]
                require(sum(costs) <= m*sum(order), "average block cost")
                tested += 1
    return tested


def check_geometry():
    count = 0
    points = tuple(product(range(-1, 2), repeat=2))
    for x, y, z in product(points, repeat=3):
        if x == y:
            continue
        a, b = sub(z, x), sub(z, y)
        for height2 in (1, 4, 9):
            lhs = (dot(a, a)+height2) * (dot(b, b)+height2)
            rhs = height2*dot(sub(x, y), sub(x, y))
            # Fermi-coordinate identity for the product of Poisson kernels.
            require(lhs - rhs == pow(dot(a, b)+height2, 2) + pow(det(a, b), 2),
                    "Poisson product")
            count += 1
        if z == y:
            continue
        u, v = sub(x, y), sub(z, y)
        ratio = div(u, v)
        lam = mul(ratio, ratio)
        k, k2 = hessian(u), hessian(v)
        for w in ((1, 0), (0, 1)):
            require(matvec(k, mul(lam, w)) == matvec(k2, w),
                    "complex mixed Hessian ratio")
            require(matvec(k, matvec(k, w)) ==
                    tuple(F(c, pow(dot(u, u), 2)) for c in w), "scaled reflection")
            count += 1
    # Derivative of the scalar ratio in (6.7), by quotient differentiation.
    for x, xp, y in product(range(-4, 5), repeat=3):
        if len({x, xp, y}) != 3:
            continue
        a, b = x-y, xp-y
        deriv = F(-2*a*b*b + 2*b*a*a, pow(b, 4))
        require(deriv == F(2*a*(x-xp), pow(b, 3)) and deriv != 0, "scalar change")
        count += 1
    return count


def check_projection():
    # Integer bases need not be orthonormal to test the polynomial identity.
    points = tuple(product(range(-1, 2), repeat=2))
    count = 0
    for u, v, w, z in product(points, repeat=4):
        a, b = u+v, w+z
        if dot(a, a)*dot(b, b) == pow(dot(a, b), 2):
            continue
        c0 = det(u, w)
        c1 = -det(v, w) - det(u, z)
        c2 = dot(v, w) - dot(u, z)
        c3 = det(v, z)
        gram = dot(a, a)*dot(b, b) - pow(dot(a, b), 2)
        size = sum(t*t for t in (c0, c1, c2, c3))
        require(size == gram + 2*c0*c3, "coefficient norm identity")
        require(2*size >= gram > 0, "uniform coefficient lower bound")
        for x, y in ((0, 0), (1, 0), (0, 1), (-3, 2), (2, -2)):
            lam = (x, y)
            lhs = det(sub(u, mul(lam, v)), sub(w, mul(lam, z)))
            rhs = c0 + c1*x + c2*y + c3*dot(lam, lam)
            require(lhs == rhs, "generalized circle polynomial")
            count += 1
    start, stop, grad = F(2, 5), F(1, 2), F(1, 4)
    require(2*start-grad > stop and 1-grad > stop, "strip linearization")
    require(stop-start == F(1, 10), "strip length exponent")
    require((stop-start)/2 == F(1, 20), "weaker strip saving in the appendix")
    return count


def check_weighted_matching():
    # Exact orthogonal two-channel mixers. Two blocks represent two distinct
    # short-time tags. A row selection need not respect the block partition.
    count = 0
    a, b = F(3, 5), F(4, 5)
    matrix = ((a, b, 0, 0), (0, 0, -b, a),
              (-b, a, 0, 0), (0, 0, a, b))
    for i in range(4):
        for j in range(4):
            require(dot(matrix[i], matrix[j]) == int(i == j), "row isometry")
    for source in product((-1, 0, 2), repeat=4):
        target = matvec(matrix, source)
        for t in (F(0), F(1, 3), F(1)):
            left = (t, 1-t, t, 1-t)
            right = (t, t, 1-t, 1-t)
            x = [w*z*z for w, z in zip(left, target)]
            y = [w*z*z for w, z in zip(right, source)]
            require(sum(x) == sum(y), "weighted total masses")
            for mask in range(16):
                rows = [i for i in range(4) if mask & (1 << i)]
                neighbors = [j for j in range(4) if any(matrix[i][j] for i in rows)]
                require(sum(x[i] for i in rows) <= sum(y[j] for j in neighbors),
                        "weighted Hall inequality")
                count += 1
    return count


def check_profiles():
    count = 0
    for n, length in ((1, 6), (2, 4)):
        grid = tuple(product(range(n+1), repeat=length))
        for a, b in product(grid, repeat=2):
            if sum(a)+sum(b) != n*length:
                continue
            c = tuple(x+y for x, y in zip(a, reversed(b)))
            if max(c) <= n:
                for j in range(length):
                    for k in range(j+1, length+1):
                        require(sum(a[j:k]) + sum(b[length-k:length-j]) ==
                                n*(k-j), "complementary time interval")
                if a[0] and b[0]:
                    # In these piecewise constant examples choose a tiny
                    # interval about a drop or inside an intermediate block.
                    i = next(i for i, x in enumerate(a) if x < n)
                    if i == 0:
                        r, t = F(2, 5), F(3, 5)
                        mean = a[0]
                    else:
                        r, t = i-F(1, 5), i+F(1, 5)
                        mean = F(a[i-1]+a[i], 2)
                    require(0 < mean < n and t-r < min(r, length-t),
                            "interior block with intermediate rate")
            else:
                require(min(c) < n, "compensating deficit")
            count += 1
    return count


# Fourth roots of unity, stored as pairs of integers. No floating point.
roots = ((1, 0), (0, 1), (-1, 0), (0, -1))


def abs2_sum(exponents):
    a, b = 0, 0
    for j in exponents:
        x, y = roots[j % 4]
        a += x
        b += y
    return a*a + b*b


def check_covariance():
    count = 0
    # Each row multiset gives a uniform law allowing repeated samples.
    samples = ((0, 1), (0, 0, 1), (0, 2), (1, 2, 3), (0, 1, 2, 3))
    for u, v in product(samples, repeat=2):
        spectra = [F(abs2_sum(k*y for y in v), pow(len(v), 2)) for k in range(4)]
        require(sum(spectra) == F(4*sum(pow(v.count(x), 2) for x in range(4)),
                                    pow(len(v), 2)), "finite Parseval")
        for k in (1, 2, 3):
            # Two Gram-matrix expressions for tr((TT*)^2).
            left = sum(spectra[(k*(x-xp)) % 4] for x, xp in product(u, repeat=2))
            right = sum(abs2_sum(k*x*(y-yp) for x in u)
                        for y, yp in product(v, repeat=2))
            require(left == F(right, pow(len(v), 2)), "fourth moment identity")
            count += 1
        for parents in ((1, 2), (1, 3), (1, 1, 2, 3)):
            freq = [(k*(x-xp)) % 4 for k in parents for x, xp in product(u, repeat=2)]
            m = sum(spectra[x] for x in freq) / len(freq)
            two = sum(spectra[(x-y) % 4] for x, y in product(freq, repeat=2))
            two /= pow(len(freq), 2)
            # Independently evaluate the squared HS norm of the covariance.
            hs = F(sum(abs2_sum(x*(y-yp) for x in freq)
                       for y, yp in product(v, repeat=2)), pow(len(v)*len(freq), 2))
            require(two == hs and two >= m*m, "shared-parent covariance inequality")
            count += 1
    # At the critical volume in Z/(m*m), a Fourier submatrix can be constant.
    for m in range(2, 14):
        subgroup = range(0, m*m, m)
        require(all(x*y % (m*m) == 0 for x, y in product(subgroup, repeat=2)),
                "flat phase comparison")
        require(F(pow(len(subgroup), 2), m*m) == 1, "critical HS norm")
        count += 1
    return count


def check_scalars():
    """Finite instances of the pivot identity, elimination and final scales."""
    values = tuple(product(range(-1, 2), repeat=2))
    unit = (1, 0)
    count = 0
    for pivot, slope in product(values, repeat=2):
        if pivot == (0, 0) or slope == (0, 0):
            continue
        z = div(slope, pivot)
        for u, v in product(values, repeat=2):
            a, b = sub(v, unit), sub(v, u)
            edge = sub(a, mul(slope, b))
            rhs = sub(sub(edge, sub(a, u)), mul(z, sub(v, mul(pivot, b))))
            require(rhs == sub(u, mul(z, v)), "pivot difference")
            count += 1
    # The third coefficient is one. Solve for the last coordinate
    # of a kernel vector and check the elimination identity.
    def add(z, w):
        return (z[0] + w[0], z[1] + w[1])

    for c, d, r, s in product(values, repeat=4):
        last = sub((0, 0), add(mul(c, r), mul(d, s)))
        for x, y, z in ((unit, (0, 1), (2, -1)), ((1, -2), (2, 3), (-1, 0))):
            lhs = mul(last, add(add(mul(c, x), mul(d, y)), z))
            rhs = add(mul(c, sub(mul(last, x), mul(r, z))),
                      mul(d, sub(mul(last, y), mul(s, z))))
            require(lhs == rhs, "complex coefficient elimination")
            count += 1
    width = F(1, 128)
    theta = width / 16
    require(F(1, 24) > F(1, 32) > F(1, 40) > F(1, 50) > 2*width,
            "circle and initial strip scales")
    require(F(1, 50)-2*width-width/50 > width/5,
            "initial direction error")
    require(width/2-width/4-width/50 > width/5,
            "successive direction error")
    require(width/5-2*theta == 3*width/40 > 0, "tangential phase error")
    require(F(1, 2)-theta > 2*theta, "mixed Taylor remainder")
    return count + 5


def main():
    checks = (
        ("block prices and offsets", check_codes),
        ("boundary kernel and mixed derivatives", check_geometry),
        ("real-plane determinant and strip exponents", check_projection),
        ("finite weighted matching", check_weighted_matching),
        ("complementary block profiles", check_profiles),
        ("Fourier fourth moment, covariance and flat example", check_covariance),
        ("scalar identities and tangential scales", check_scalars),
    )
    for name, check in checks:
        print("PASS  {}  ({} cases)".format(name, check()))
    print("Finite identities and examples only. The analytic argument is not machine-checked.")


if __name__ == "__main__":
    main()
