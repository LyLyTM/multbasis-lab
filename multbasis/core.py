"""Exact census of 2-dimensional algebras over finite fields and their
multiplicative bases.

A 2-dimensional algebra over F_q is encoded by its 8 structure constants
``c`` with ``e_i * e_j = sum_k c[(i*2+j)*2+k] * e_k`` for a fixed basis
``(e_0, e_1)``.  A multiplicative basis is a basis whose pairwise products
are scalar multiples of basis vectors; modulo rescaling and reordering it
is an unordered pair of distinct 1-dimensional subspaces (lines) such that
the product of representatives of any two of the lines lies in one of the
two lines.  Isomorphism classes are computed by orbit enumeration under
GL_2(F_q); pairs (algebra, multiplicative basis) by orbit enumeration
under the monomial group (rescaling + swap), which is exactly the group
of isomorphisms preserving the distinguished pair of lines.

Fields: prime fields F_p and GF(4), GF(8), GF(9), GF(25) via irreducible
polynomials, all with precomputed operation tables.  Standard library only.
"""

import itertools
from collections import Counter

# q -> (p, degree, irreducible polynomial coefficients low-to-high over F_p)
_FIELD_SPECS = {
    4: (2, 2, (1, 1, 1)),    # x^2 + x + 1 over F_2
    8: (2, 3, (1, 1, 0, 1)),  # x^3 + x + 1 over F_2
    9: (3, 2, (1, 0, 1)),    # x^2 + 1 over F_3
    25: (5, 2, (2, 0, 1)),   # x^2 + 2 over F_5
}


class Field:
    """Finite field F_q with elements 0..q-1 and operation tables."""

    def __init__(self, q):
        if q in _FIELD_SPECS:
            p, deg, irr = _FIELD_SPECS[q]
        else:
            p, deg, irr = q, 1, (0, 1)
            if any(q % d == 0 for d in range(2, int(q ** 0.5) + 1)):
                raise ValueError(f"unsupported field size {q}")
        self.q, self.p, self.deg = q, p, deg
        digits = []
        for x in range(q):
            ds, v = [], x
            for _ in range(deg):
                ds.append(v % p)
                v //= p
            digits.append(tuple(ds))

        def encode(ds):
            v = 0
            for d in reversed(ds):
                v = v * p + d
            return v

        self.add = [[0] * q for _ in range(q)]
        self.mul = [[0] * q for _ in range(q)]
        for x in range(q):
            for y in range(q):
                self.add[x][y] = encode(
                    tuple((a + b) % p for a, b in zip(digits[x], digits[y])))
                # polynomial product, then reduce modulo irr
                prod = [0] * (2 * deg - 1)
                for i, a in enumerate(digits[x]):
                    for j, b in enumerate(digits[y]):
                        prod[i + j] = (prod[i + j] + a * b) % p
                for k in range(2 * deg - 2, deg - 1, -1):
                    coef = prod[k]
                    if coef:
                        for j in range(deg + 1):
                            prod[k - deg + j] = (
                                prod[k - deg + j] - coef * irr[j]) % p
                self.mul[x][y] = encode(tuple(prod[:deg]))
        self.neg = [next(y for y in range(q) if self.add[x][y] == 0)
                    for x in range(q)]
        self.inv = [None] + [next(y for y in range(1, q)
                                   if self.mul[x][y] == 1)
                              for x in range(1, q)]

    def A(self, x, y):
        return self.add[x][y]

    def M(self, x, y):
        return self.mul[x][y]


def prod(F, c, x, y):
    """Product of vectors x, y in the algebra with constants c."""
    out = [0, 0]
    for i in range(2):
        for j in range(2):
            coef = F.M(x[i], y[j])
            if coef:
                base = (i * 2 + j) * 2
                out[0] = F.A(out[0], F.M(coef, c[base]))
                out[1] = F.A(out[1], F.M(coef, c[base + 1]))
    return tuple(out)


def lines(F):
    """Canonical representatives of the q+1 one-dimensional subspaces."""
    reps = []
    for v in itertools.product(range(F.q), repeat=2):
        if v == (0, 0):
            continue
        for a in v:
            if a:
                inv = F.inv[a]
                nv = tuple(F.M(x, inv) for x in v)
                break
        if nv not in reps:
            reps.append(nv)
    return reps


def _cross(F, p, v):
    return F.A(F.M(p[0], v[1]), F.neg[F.M(p[1], v[0])])


def mult_bases(F, c, L=None):
    """All multiplicative bases modulo rescaling/order, as line pairs."""
    L = L if L is not None else lines(F)
    out = []
    for a, b in itertools.combinations(L, 2):
        if all(_cross(F, prod(F, c, x, y), a) == 0
               or _cross(F, prod(F, c, x, y), b) == 0
               for x in (a, b) for y in (a, b)):
            out.append((a, b))
    return out


def _with_inverse(F, P):
    a, b, cc, d = P
    det = F.A(F.M(a, d), F.neg[F.M(b, cc)])
    di = F.inv[det]
    inv = (F.M(d, di), F.M(F.neg[b], di), F.M(F.neg[cc], di), F.M(a, di))
    return (P, inv)


def gl2(F):
    """All of GL_2(F_q) as (matrix, inverse) pairs, columns = new basis."""
    return [_with_inverse(F, P)
            for P in itertools.product(range(F.q), repeat=4)
            if F.A(F.M(P[0], P[3]), F.neg[F.M(P[1], P[2])])]


def monomial(F):
    """Rescaling + swap group: isomorphisms preserving the line pair."""
    return [_with_inverse(F, P)
            for s in range(1, F.q) for t in range(1, F.q)
            for P in [(s, 0, 0, t), (0, s, t, 0)]]


def transform(F, c, Pinv):
    """Structure constants in the new basis given by the columns of P."""
    (a, b, cc, d), inv = Pinv
    basis = [(a, cc), (b, d)]
    out = [0] * 8
    for i in range(2):
        for j in range(2):
            p = prod(F, c, basis[i], basis[j])
            out[(i * 2 + j) * 2] = F.A(F.M(inv[0], p[0]), F.M(inv[1], p[1]))
            out[(i * 2 + j) * 2 + 1] = F.A(F.M(inv[2], p[0]),
                                            F.M(inv[3], p[1]))
    return tuple(out)


def census_classes(q):
    """Isomorphism classes of 2D algebras over F_q by orbit enumeration.

    Returns (F, classes) with classes[canonical] = (mb_count, orbit_size).
    Orbit sizes sum to q^8; mb_count is an isomorphism invariant, so the
    labelled-table distribution is the orbit-size-weighted class one.
    """
    F = Field(q)
    GL = gl2(F)
    L = lines(F)
    classes = {}
    visited = set()
    for c in itertools.product(range(q), repeat=8):
        if c in visited:
            continue
        orbit = {transform(F, c, P) for P in GL}
        visited |= orbit
        classes[min(orbit)] = (len(mult_bases(F, c, L)), len(orbit))
    return F, classes


def is_associative(F, c):
    E = [(1, 0), (0, 1)]
    return all(prod(F, c, prod(F, c, x, y), z)
               == prod(F, c, x, prod(F, c, y, z))
               for x in E for y in E for z in E)


def is_commutative(F, c):
    return prod(F, c, (1, 0), (0, 1)) == prod(F, c, (0, 1), (1, 0))


def has_identity(F, c):
    return any(all(prod(F, c, e, x) == x and prod(F, c, x, e) == x
                   for x in [(1, 0), (0, 1)])
               for e in itertools.product(range(F.q), repeat=2))


def pair_types(q):
    """Iso types of (algebra, multiplicative basis) over F_q.

    A multiplicative table w.r.t. (e_0, e_1) has each of the 4 products
    equal to 0 or a nonzero multiple of e_0 or e_1: (2q-1)^4 tables.
    Two are equivalent as pairs iff a monomial map sends one to the
    other.  Also returns the pattern census: target-line pattern of the
    4 products (0 = zero product, 1/2 = multiple of e_0/e_1) up to swap.
    """
    F = Field(q)
    opts = [(0, 0)] + [(a, 0) for a in range(1, q)] \
        + [(0, a) for a in range(1, q)]
    monos = monomial(F)
    visited = set()
    reps = []
    for combo in itertools.product(opts, repeat=4):
        c = tuple(v for pair in combo for v in pair)
        if c in visited:
            continue
        visited |= {transform(F, c, m) for m in monos}
        reps.append(c)

    def pattern(c):
        pat = tuple(0 if c[2 * i] == 0 and c[2 * i + 1] == 0
                    else (1 if c[2 * i + 1] == 0 else 2) for i in range(4))
        swap = {0: 0, 1: 2, 2: 1}
        pat2 = tuple(swap[pat[i]] for i in (3, 2, 1, 0))
        return min(pat, pat2)

    return {
        "tables": len(opts) ** 4,
        "types": len(reps),
        "patterns": Counter(pattern(c) for c in reps),
        "reps": reps,
    }


def degeneration_limits(F, c):
    """1-parameter-subgroup limits of c with weights (0, 1).

    For each ordered pair of distinct lines (weight-0 line, weight-1
    line), rescale the second basis vector by t and let t -> 0.  The
    limit exists iff no structure constant has negative t-exponent
    w_i + w_j - w_k; surviving constants are those with exponent 0.
    Every such limit has the weight lines as a multiplicative basis of
    the special form f0^2 = a f0, f0 f1 = b f1, f1 f0 = g f1, f1^2 = 0.
    """
    out = []
    for a, b in itertools.permutations(lines(F), 2):
        P = (a[0], b[0], a[1], b[1])
        t = transform(F, c, _with_inverse(F, P))
        w = (0, 1)
        lim, ok = [], True
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    e = w[i] + w[j] - w[k]
                    v = t[(i * 2 + j) * 2 + k]
                    if e < 0 and v:
                        ok = False
                    lim.append(v if e == 0 else 0)
        if ok:
            out.append(tuple(lim))
    return out


def limit_family_table(a, b, g):
    """f0^2 = a f0, f0 f1 = b f1, f1 f0 = g f1, f1^2 = 0."""
    return (a, 0, 0, b, 0, g, 0, 0)


def basis_coeffs(F, c, a, b):
    """For a multiplicative basis (lines a, b): (target, coefficient) of
    each of the 4 products w.r.t. representatives a, b; target None and
    coefficient 0 for a zero product."""
    out = []
    for x in (a, b):
        for y in (a, b):
            p = prod(F, c, x, y)
            if p == (0, 0):
                out.append((None, 0))
            elif _cross(F, p, a) == 0:
                k = 0 if a[0] else 1
                out.append((0, F.M(p[k], F.inv[a[k]])))
            else:
                k = 0 if b[0] else 1
                out.append((1, F.M(p[k], F.inv[b[k]])))
    return out


def refined_basis_counts(F, c, L=None):
    """(nonzero-product bases, unit-coefficient bases) among mult bases.

    Lab-defined refinements: a basis is nonzero-product if all 4
    products are nonzero; unit-coefficient if rescaling the two basis
    vectors can make every nonzero product coefficient equal to 1.
    (The source abstract mentions strictly/almost strictly
    multiplicative bases without defining them; these are not claimed
    to be the authors' notions.)
    """
    L = L if L is not None else lines(F)
    nz = unit = 0
    for a, b in mult_bases(F, c, L):
        coeffs = basis_coeffs(F, c, a, b)
        if all(t is not None for t, _ in coeffs):
            nz += 1
        for s in range(1, F.q):
            done = False
            for t in range(1, F.q):
                sc = [s, t]
                if all(tgt is None or F.M(
                        cf, F.M(sc[i], F.M(sc[j], F.inv[sc[tgt]]))) == 1
                       for idx, (tgt, cf) in enumerate(coeffs)
                       for i, j in [(idx // 2, idx % 2)]):
                    unit += 1
                    done = True
                    break
            if done:
                break
    return nz, unit


def _image_pair_reps(F):
    """Ordered independent pairs in F_q^3 up to monomial maps."""
    q = F.q
    vecs = [v for v in itertools.product(range(q), repeat=3)
             if v != (0, 0, 0)]

    def indep(x, y):
        return any(F.A(F.M(x[i], y[j]), F.neg[F.M(x[j], y[i])])
                   for i in range(3) for j in range(3))

    pairs = [(x, y) for x in vecs for y in vecs if indep(x, y)]
    monos = [(perm, scales)
             for perm in itertools.permutations(range(3))
             for scales in itertools.product(range(1, q), repeat=3)]

    def act(m, v):
        perm, scales = m
        return tuple(F.M(scales[i], v[perm[i]]) for i in range(3))

    visited, reps = set(), []
    for p in pairs:
        if p in visited:
            continue
        visited |= {(act(m, p[0]), act(m, p[1])) for m in monos}
        reps.append(p)
    return reps


def embed3(F, c, reps=None):
    """Search an embedding of the 2D algebra c into a 3-dimensional
    algebra with a multiplicative basis over the same field.

    The ambient algebra has basis (e_0, e_1, e_2) with each of the 9
    products 0 or a nonzero multiple of a basis vector; the embedding
    sends the algebra basis to an ordered independent pair (x, y),
    taken up to monomial symmetry of the ambient basis.  Backtracking
    over the 9 ambient products with the 4 homomorphism equations as
    constraints.  Returns (x, y, ambient_products) or None; None is a
    proof that no such 3-dimensional ambient algebra exists.
    """
    q = F.q
    reps = reps if reps is not None else _image_pair_reps(F)
    domain = [(0, 0, 0)] + [tuple(cf if i == k else 0 for i in range(3))
                             for k in range(3) for cf in range(1, q)]
    for x, y in reps:
        def img(v):
            return tuple(F.A(F.M(v[0], x[i]), F.M(v[1], y[i]))
                         for i in range(3))

        targets = [img(prod(F, c, a, b))
                   for a in [(1, 0), (0, 1)] for b in [(1, 0), (0, 1)]]
        eqs = []
        for (u, v), t in zip([(x, x), (x, y), (y, x), (y, y)], targets):
            terms = [(i * 3 + j, F.M(u[i], v[j]))
                     for i in range(3) for j in range(3) if F.M(u[i], v[j])]
            eqs.append((terms, t))
        freq = Counter(idx for terms, _ in eqs for idx, _ in terms)
        order = sorted(range(9), key=lambda i: -freq[i])
        assign = [None] * 9

        def partial_ok():
            for terms, t in eqs:
                s = [0, 0, 0]
                for idx, coef in terms:
                    a = assign[idx]
                    if a is None:
                        break
                    for k in range(3):
                        s[k] = F.A(s[k], F.M(coef, a[k]))
                else:
                    if tuple(s) != t:
                        return False
            return True

        def bt(pos):
            if pos == 9:
                return partial_ok()
            idx = order[pos]
            for val in domain:
                assign[idx] = val
                if partial_ok() and bt(pos + 1):
                    return True
            assign[idx] = None
            return False

        if bt(0):
            return (x, y, tuple(assign))
    return None


def quadratic_field_algebra(q):
    """GF(q^2) as a 2-dimensional algebra over F_q, basis (1, w).

    q odd: w^2 = d for a nonsquare d.  q even: w^2 = w + c with
    Tr(c) = 1 (c = 1 for q = 2, c = a primitive element for q = 4).
    """
    F = Field(q)
    if q % 2 == 1:
        d = next(x for x in range(2, q) if pow(x, (q - 1) // 2, q) == q - 1)
        return F, (1, 0, 0, 1, 0, 1, d, 0)
    c = 1 if q == 2 else 2
    return F, (1, 0, 0, 1, 0, 1, c, 1)
