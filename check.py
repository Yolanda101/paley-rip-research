"""Finite checks for the Paley RIP working paper. Python 3.11+; standard library."""
from cmath import exp
from decimal import Decimal, localcontext
from math import isqrt, pi, sqrt


def require(condition, message):
    if not condition:
        raise ValueError(message)


def character_table(p):
    require(p % 4 == 1 and all(p % d for d in range(2, isqrt(p) + 1)),
            f'invalid prime order {p}')
    chi = [-1] * p
    chi[0] = 0
    for j in range(1, (p + 1) // 2):
        chi[j * j % p] = 1
    return chi


def witness(p):
    chi = character_table(p)
    with localcontext() as ctx:
        ctx.prec = 50
        logp = Decimal(p).ln()
        k = int(Decimal(p) / logp)
        # The correctly rounded logarithm lies between its two neighbours.
        require(k * logp.next_plus() < p < (k + 1) * logp.next_minus(),
                'unresolved floor')
    n = chi.index(-1)
    num = 2 * sum((k - d) * chi[d] for d in range(1, k))
    # Independent construction of every symbol in the numerator via Euler's criterion.
    euler_sum = 0
    for d in range(1, k):
        residue = pow(d, (p - 1) // 2, p)
        require(residue in (1, p - 1), 'Euler criterion')
        euler_sum += (k - d) * (1 if residue == 1 else -1)
    require(num == 2 * euler_sum, 'numerator disagreement')
    require(num > 0 and 4 * num * num > p * k * k, 'half threshold')
    return k, n, num, num / (k * sqrt(p))


def point_vector(z, p):
    return (1, 0) if z == p else (z, 1)


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def projective_checks(p):
    chi = character_table(p)
    vec = [point_vector(i, p) for i in range(p + 1)]
    c = [[chi[det(u, v) % p] for v in vec] for u in vec]
    for i in range(p + 1):
        for j in range(p + 1):
            require(sum(a * b for a, b in zip(c[i], c[j])) == p * (i == j),
                    'conference identity')
    nonsquare = chi.index(-1)
    for a, b, e, d in [(1, 1, 0, 1), (0, 1, 1, 0), (nonsquare, 1, 0, 1), (2, 1, 1, 1)]:
        perm, signs = [], []
        for x, y in vec:
            u, v = (a * x + b * y) % p, (e * x + d * y) % p
            perm.append(u * pow(v, -1, p) % p if v else p)
            signs.append(chi[v if v else u])
        require(len(set(perm)) == p + 1, 'projective bijection')
        for i in range(p + 1):
            for j in range(p + 1):
                expected = chi[(a * d - b * e) % p] * signs[i] * signs[j] * c[i][j]
                require(c[perm[i]][perm[j]] == expected, 'projective conjugation')
    # Check the augmented frame against the homogeneous determinant formula.
    rows = [0] + [t for t in range(p) if chi[t] == 1]
    frame = [[(1 if t == 0 else 0) if j == p else
              (1 if t == 0 else sqrt(2)) * exp(2j * pi * (t * j % p) / p) / sqrt(p)
              for j in range(p + 1)] for t in rows]
    for i in range(p + 1):
        for j in range(p + 1):
            gram = sum(row[i].conjugate() * row[j] for row in frame)
            require(abs(gram - (i == j) - c[i][j] / sqrt(p)) < 2e-12, 'Fourier Gram')
    # Directly check triangular coefficients, Fourier masses and the stated tail bound.
    for k in range(1, p + 1):
        m = (k + 1) // 2
        tri = list(range(1, m + 1)) + list(range(m - 1, 0, -1))
        require(3 * sum(q*q for q in tri) == 2*m**3 + m, 'triangular norm')
        weights = [abs(sum(exp(2j*pi*(t*j % p)/p) for j in range(k)))**2/(p*k)
                   for t in range(p)]
        require(abs(sum(weights) - 1) < 1e-12, 'packet normalization')
        for radius in range(1, (p + 1) // 2):
            tail = sum(w for j, w in enumerate(weights) if min(j, p-j) > radius)
            require(tail <= p / (2*k*radius) + 1e-12, 'packet tail')


def main():
    print('p     K     n(p)  numerator   signed distortion')
    for p in (97, 241, 1009, 2689, 87481):
        k, n, num, distortion = witness(p)
        print(f'{p:5} {k:5} {n:5} {num:10}   {distortion:.9f}')
        if p == 87481:
            require((k, n, num) == (7687, 29, 2006078), 'paper example')
    for p in (5, 13, 17, 29, 41):
        projective_checks(p)
    print('Passed all integer certificates, projective symmetries and finite Fourier checks.')


if __name__ == '__main__':
    main()
