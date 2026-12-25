"""Benchmark tables for multbasis-lab (exact, deterministic).

Run: python3 -m benchmarks.bench
"""

import itertools
import time
from collections import Counter
from fractions import Fraction

from multbasis.core import (
    Field, census_classes, degeneration_limits, embed3, has_identity,
    is_associative, is_commutative, limit_family_table, lines, mult_bases,
    pair_types, quadratic_field_algebra, refined_basis_counts,
)


def table1_census():
    print("== 1. Census of 2D algebras over F_q: classes and mb counts ==")
    data = {}
    for q in (2, 3, 4, 5):
        t = time.time()
        F, classes = census_classes(q)
        class_dist = Counter(mb for mb, _ in classes.values())
        table_dist = Counter()
        for mb, osz in classes.values():
            table_dist[mb] += osz
        assert sum(table_dist.values()) == q ** 8
        with_mb = sum(v for mb, v in table_dist.items() if mb >= 1)
        print(f"q={q} classes={len(classes)} "
              f"class_mb={dict(sorted(class_dist.items()))}")
        print(f"     table_mb={dict(sorted(table_dist.items()))} "
              f"tables_with_mb={with_mb}/{q ** 8} "
              f"({with_mb / q ** 8:.4f}) [{time.time() - t:.1f}s]")
        data[q] = (F, classes)
    return data


def table2_properties(data):
    print("== 2. Associative / commutative / unital by mb count ==")
    for q, (F, classes) in data.items():
        for name, f in (("assoc", is_associative), ("comm", is_commutative),
                        ("unital", has_identity)):
            d = Counter((mb, f(F, c)) for c, (mb, _) in classes.items())
            total = sum(v for (mb, yes), v in d.items() if yes)
            print(f"q={q} {name} total={total} by_mb="
                  f"{sorted((mb, v) for (mb, yes), v in d.items() if yes)}")
        viol = sum(1 for c in classes
                   if has_identity(F, c) and not is_associative(F, c))
        viol_c = sum(1 for c in classes
                     if has_identity(F, c) and not is_commutative(F, c))
        print(f"q={q} unital-but-not-assoc={viol} "
              f"unital-but-not-comm={viol_c}")


def table3_max(data):
    print("== 3. Maximal mb count and which values occur ==")
    for q, (F, classes) in data.items():
        maxmb = max(mb for mb, _ in classes.values())
        at_max = sorted(c for c, (mb, _) in classes.items() if mb == maxmb)
        values = sorted({mb for mb, _ in classes.values()})
        print(f"q={q} max_mb={maxmb} (=q(q+1)/2={q * (q + 1) // 2}) "
              f"classes_at_max={len(at_max)} values_present={values}")
        for c in at_max:
            print(f"     {c} assoc={is_associative(F, c)} "
                  f"comm={is_commutative(F, c)}")


def table4_pair_types():
    print("== 4. (algebra, multiplicative basis) iso types by q ==")
    pts = {}
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13):
        t = time.time()
        r = pair_types(q)
        pts[q] = r["types"]
        print(f"q={q} mult_tables={r['tables']} pair_types={r['types']} "
              f"patterns={len(r['patterns'])} [{time.time() - t:.1f}s]")
    # quadratic through odd q=3,5,7, checked at q=11,13
    qs = [3, 5, 7]
    A = [[Fraction(q * q), Fraction(q), Fraction(1), Fraction(pts[q])]
         for q in qs]
    for i in range(3):
        piv = A[i][i]
        A[i] = [x / piv for x in A[i]]
        for j in range(3):
            if j != i:
                f = A[j][i]
                A[j] = [x - f * y for x, y in zip(A[j], A[i])]
    coef = [A[i][3] for i in range(3)]
    print(f"odd-q quadratic fit through 3,5,7: {coef}")
    for q in (11, 13):
        pred = coef[0] * q * q + coef[1] * q + coef[2]
        print(f"q={q} actual={pts[q]} quadratic_prediction={pred} "
              f"diff={pts[q] - pred}")
    return pts


def table5_degeneration(data):
    print("== 5. 1-PS degeneration: mb count before -> after ==")
    for q in (2, 3, 5):
        F, classes = data[q]
        L = lines(F)
        trans = Counter()
        for c, (mb, _) in classes.items():
            for lim in degeneration_limits(F, c):
                trans[(mb, len(mult_bases(F, lim, L)))] += 1
        drops = sum(v for (a, b), v in trans.items() if b < a)
        rises = sum(v for (a, b), v in trans.items() if b > a)
        to_zero = sum(v for (a, b), v in trans.items() if a >= 1 and b == 0)
        print(f"q={q} transitions={dict(sorted(trans.items()))}")
        print(f"     drops={drops} rises={rises} disappear_to_0={to_zero}")


def table6_limit_family():
    print("== 6. Limit family f0^2=a f0, f0 f1=b f1, f1 f0=g f1, f1^2=0 ==")
    for q in (2, 3, 4, 5, 7, 11):
        F = Field(q)
        L = lines(F)
        dist = Counter(
            len(mult_bases(F, limit_family_table(a, b, g), L))
            for a, b, g in itertools.product(range(q), repeat=3))
        print(f"q={q} mb_dist_over_(a,b,g)={dict(sorted(dist.items()))} "
              f"max={q * (q + 1) // 2}")


def table7_embedding(data):
    print("== 7. Embedding mb=0 classes into 3D mult-basis algebra ==")
    for q in (2, 3):
        F, classes = data[q]
        mb0 = [c for c, (mb, _) in sorted(classes.items()) if mb == 0]
        t = time.time()
        ok = sum(1 for c in mb0 if embed3(F, c) is not None)
        print(f"q={q} mb0_classes={len(mb0)} embed_dim3={ok}/{len(mb0)} "
              f"[{time.time() - t:.1f}s]")


def table8_quadratic_field(data):
    print("== 8. GF(q^2) over F_q and the 3 unital classes ==")
    for q in (2, 3, 4, 5, 7, 11, 13):
        F, c = quadratic_field_algebra(q)
        print(f"q={q} GF(q^2) mb={len(mult_bases(F, c))} "
              f"assoc={is_associative(F, c)} unital={has_identity(F, c)}")
    for q, (F, classes) in data.items():
        au = sorted(mb for c, (mb, _) in classes.items()
                    if is_associative(F, c) and has_identity(F, c))
        print(f"q={q} assoc+unital classes mb={au}")


def table9_refined(data):
    print("== 9. Nonzero-product and unit-coefficient bases (lab-defined) ==")
    for q in (2, 3, 5):
        F, classes = data[q]
        L = lines(F)
        nz_dist, unit_dist = Counter(), Counter()
        for c in classes:
            nz, unit = refined_basis_counts(F, c, L)
            nz_dist[nz] += 1
            unit_dist[unit] += 1
        print(f"q={q} nonzero_dist={dict(sorted(nz_dist.items()))}")
        print(f"q={q} unit_dist={dict(sorted(unit_dist.items()))}")


def table10_patterns():
    print("== 10. Pair types per target-line pattern, q=5 vs q=13 ==")
    r5, r13 = pair_types(5), pair_types(13)
    by_nonzero5, by_nonzero13 = Counter(), Counter()
    for pat, v in r5["patterns"].items():
        by_nonzero5[sum(1 for x in pat if x)] += v
    for pat, v in r13["patterns"].items():
        by_nonzero13[sum(1 for x in pat if x)] += v
    print(f"q=5 types_by_nonzero_products={dict(sorted(by_nonzero5.items()))}")
    print(f"q=13 types_by_nonzero_products="
          f"{dict(sorted(by_nonzero13.items()))}")
    top = sorted(r13["patterns"].items(), key=lambda kv: -kv[1])[:5]
    print(f"q=13 largest patterns (pattern, types): {top}")


def main():
    t0 = time.time()
    data = table1_census()
    table2_properties(data)
    table3_max(data)
    table4_pair_types()
    table5_degeneration(data)
    table6_limit_family()
    table7_embedding(data)
    table8_quadratic_field(data)
    table9_refined(data)
    table10_patterns()
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
