#!/usr/bin/env python3
"""Exact arithmetic checks for Unit distances and rich spheres in three dimensions."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import NamedTuple
import json
import os


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def incidence_costs(d, r, t):
    """Powers of n after summing over the coarse blocks."""
    blocks = 3 * r
    queries = 1 - r
    centers = 1 - 3 * r
    circles = 2 - 3 * r - 3 * d
    return {
        "fine_visits": 1 + 2 * d,
        "fine_cells": 3 * d,
        "coarse_cells": blocks,
        "tangencies": blocks + circles,
        "exceptional_surfaces": blocks + F(3, 5) * queries
        + F(4, 5) * centers + F(2, 15) * circles,
        "linear_queries": blocks + queries,
        "exceptional_centers": blocks + centers + circles / 3,
        "separators": blocks + F(3, 5) * queries + F(4, 5) * centers + F(2, 5) * t,
        "separator_centers": blocks + centers + 2 * t,
        "leaf_incidences": blocks + F(2, 3) * (queries + circles) - t / 3,
        "circle_visits": blocks + circles + t,
        "initial_cuts": blocks + F(4, 3) * circles,
    }


def affine_basis(dimension):
    """An affine function is determined by its values at these points."""
    yield (F(0),) * dimension
    for coordinate in range(dimension):
        yield tuple(F(i == coordinate) for i in range(dimension))


def unit_distance_exponents():
    d, r, t = (F(x, 69) for x in (17, 13, 16))
    target = F(103, 69)
    previous = F(295, 197)
    require(0 < r < d < F(1, 3) and t > 0, "partition scales")
    require(F(3, 2) - target == F(1, 138), "new saving")
    require(F(3, 2) - previous == F(1, 394), "earlier saving")
    require(previous - target == F(64, 13593), "difference of exponents")
    ratio = (F(3, 2) - target) / (F(3, 2) - previous)
    require(ratio == F(197, 69), "ratio of savings")

    sizes = [3 * r, 1 - r, 1 - 3 * r, 2 - 3 * r - 3 * d, t]
    require([69 * x for x in sizes] == [39, 56, 30, 48, 16], "block sizes")
    costs = incidence_costs(d, r, t)
    expected = {
        "fine_visits": 103, "fine_cells": 51, "coarse_cells": 39,
        "tangencies": 87, "exceptional_surfaces": 103, "linear_queries": 95,
        "exceptional_centers": 85, "separators": 103, "separator_centers": 101,
        "leaf_incidences": 103, "circle_visits": 103, "initial_cuts": 103,
    }
    require({k: 69 * v for k, v in costs.items()} == expected, "cost table")
    tight = [name for name, value in costs.items() if value == target]
    require(max(costs.values()) == target and len(tight) == 6, "six active costs")

    weights = {"fine_visits": 13, "leaf_incidences": 6,
               "circle_visits": 2, "initial_cuts": 2}
    for triple in affine_basis(3):
        values = incidence_costs(*triple)
        mean = sum(weight * values[name] for name, weight in weights.items()) / sum(weights.values())
        require(mean == target, "affine dual identity at {}".format(triple))
    return {
        "target": str(target), "previous": str(previous), "saving_ratio": str(ratio),
        "scales": {"D": str(d), "R": str(r), "T": str(t)},
        "cost_exponents": {name: str(value) for name, value in costs.items()},
        "tight_costs": tight, "dual_weights": weights, "dual_sum": sum(weights.values()),
    }


def ceil_root_ratio(numerator, denominator, power):
    """Least positive integer z with denominator * z**power >= numerator."""
    low, high = 0, 1
    while denominator * high**power < numerator:
        high *= 2
    while high - low > 1:
        mid = (low + high) // 2
        if denominator * mid**power < numerator:
            low = mid
        else:
            high = mid
    return high


def surface_and_tree():
    # z is within a factor two of M^(3/5) A^(-1/5).  The exponent
    # pair in M / (z/2)^2 is that of (A^2/M)^(1/5), giving the
    # population lower bound M/z^2 >= (A^2/M)^(1/5)/4 > 1/4.
    zm, za = F(3, 5), F(-1, 5)
    require((1 - 2 * zm, -2 * za) == (F(-1, 5), F(2, 5)), "cell population powers")
    require((1 - F(2, 3) * zm, F(2, 3) * (1 - za)) == (zm, 1 + za),
            "planar cell and boundary balance")
    cases = 0
    for a in list(range(2, 25)) + [100, 1000, 10**6]:
        lo, hi = ceil_root_ratio(a, 1, 3), a * a - 1
        if a < 25:
            populations = range(lo, hi + 1)
        else:
            populations = sorted({lo + i * (hi - lo) // 40 for i in range(41)})
        for m in populations:
            z = ceil_root_ratio(m**3, a, 5)
            require(a * (z - 1)**5 < m**3 <= a * z**5, "partition degree rounding")
            require(m**3 >= a and m < a * a and 4 * m > z * z, "cell population")
            cases += 1

    internal = F(1, 20)
    cut = F(48, 69) * internal
    separator = F(6, 5) * internal
    leaf = internal / 3 + 2 * internal / 3
    require(cut <= internal and separator < F(1, 4), "initial cut and separator losses")
    require(max(cut, internal) < F(1, 4) and leaf < F(1, 2), "leaf losses")
    # Exponents of t in separator Hölder and T in leaf Hölder.
    require(-F(6, 5) + F(8, 5) == F(2, 5), "separator scaling")
    require(-1 + F(2, 3) == -F(1, 3), "leaf scaling")
    return {"cell_population_lower_bound": "1/4 (strict)", "integer_cases": cases,
            "losses_in_units_of_epsilon": {"rho": str(internal), "initial_cuts": str(cut),
                                            "separator_mixed": str(separator), "leaf_mixed": str(leaf)}}


def ceil_log(n, base):
    exponent, power = 0, 1
    while power < n:
        power *= base
        exponent += 1
    return exponent


def sphere_estimates():
    # At X = m/k^(3/2), check the two exponents of each monomial.
    xm, xk = F(1), F(-3, 2)
    powers = [(1 + 3 * xm, -1 + 3 * xk), (3 + xm, -4 + xk), (4 * xm, 4 * xk)]
    require(powers == [(4, F(-11, 2)), (4, F(-11, 2)), (4, -6)], "level sums")
    c0 = F(1, 100)
    # Uniform inequalities from J <= h, k,s >= 400 c h, c >= 1.
    loss = F(6, 100) + F(1, 200)
    require(loss < F(1, 2), "path loss including last peeling")
    require(max(c0, 100 * c0**2) <= F(1, 8), "terminal quadratic coefficient")
    require(2 / (F(1, 4) - F(1, 8)) == 16, "terminal linear bound")

    # Integer stopping tests also exercise J=0 and positive-depth examples.
    cases = {"root_only": 0, "subdivided": 0}
    c = 20
    for b, m in product((2, 10, 100), (10**7, 10**10, 10**16)):
        h = 2 + ceil_log((2 * m)**2, b)
        s = 400 * c * h
        for k in sorted({3 * s, m // 3, m}):
            if k < 3 * s or k > m:
                continue
            lam = F(k, 100 * h)
            j, scale = 0, 1
            while 10000 * h * m**2 > k**3 * scale**2:
                j += 1
                scale *= b
            u = F(m, scale)
            require(j <= h and 10000 * h * u**2 <= k**3, "terminal depth")
            if j:
                require(10000 * h * (u * b)**2 > k**3, "first stopping level")
            require(c * F(2 * k, s) <= lam / 2, "weight absorption")
            lost = 3 * (j + 1) * lam + j * max(1, F(2 * k, s))
            require(lost <= F(k, 2), "surviving assigned points")
            require(u * max(1, u / lam) <= F(k**2, 8), "terminal overlap")
            cases["subdivided" if j else "root_only"] += 1
    require(all(cases.values()), "both terminal cases")
    return {"level_monomials_m_k": [[str(a), str(b)] for a, b in powers],
            "path_loss_fraction_at_most": str(loss), "terminal_constant": str(c0),
            "survivor_bound": "16 u_J/k", "parameter_examples": cases}


def sharpness():
    require(F(1, 3) < F(2, 5), "strict circle fraction")
    require((4 * 4 - 5 * 3, 4 - 3, 2) == (1, 1, 2), "fixed-layer powers in L")

    def powers(c, c1, p):
        em, ek = 5 + 4 * c, 1 + 4 * c
        return (4 * em - 5 * ek, c1 + 4 * em - F(11, 2) * ek,
                2 * em - p - 2 * ek, em - ek)

    # Each gap is affine in the parameters. Checking an affine basis
    # certifies these formulas for all p,c1,C; their signs follow from
    # p>1, C>=3 and 6C>c1+15/2.
    for c, c1, p in affine_basis(3):
        gaps = tuple(7 - power for power in powers(c, c1, p))
        require(gaps == (4 * c - 8, 6 * c - c1 - F(15, 2), p - 1, 3),
                "sharpness gap coefficients")
    examples = 0
    for c1, p in product([F(0), F(7, 4), F(100)], [F(10001, 10000), F(3, 2), F(2)]):
        c = max(3, (c1 + F(15, 2)) // 6 + 1)
        exponents = powers(c, c1, p)
        eps = (7 - max(exponents)) / (2 * (5 + 4 * c))
        require(eps > 0 and max(exponents) + eps * (5 + 4 * c) < 7, "polynomial gap")
        examples += 1
    return {"strict_alpha": "2/5", "circle_fraction": "1/3", "fixed_layer_powers_in_L":
            {"spheres": 2, "m^4/k^5": 1, "m/k": 1}, "sphere_exponent_in_s": 7,
            "gaps_in_s": ["4C-8", "6C-c1-15/2", "p-1", "3"], "loss_examples": examples}


class Point(NamedTuple):
    # In the original Euclidean coordinates:
    # (xcoef*sqrt(radius2)/2, ycoef*sqrt(3*radius2)/2, z).
    xcoef: int
    ycoef: int
    z: int
    radius2: int


@lru_cache(maxsize=None)
def squarefree_part(n):
    """Return a,d with n=a^2*d and d squarefree."""
    outside, inside, factor = 1, 1, 2
    while factor * factor <= n:
        count = 0
        while n % factor == 0:
            n //= factor
            count += 1
        outside *= factor**(count // 2)
        if count % 2:
            inside *= factor
        factor += 1
    return outside, inside * n


def plane_counts(points):
    """Size of the sphere section through each triple, using exact determinants."""
    # Rescale x by 2 and y by 2/sqrt(3). This preserves coplanarity.
    # An xy minor is an integer times sqrt(d) for a squarefree d.
    minors = {}
    for i, j in combinations(range(len(points)), 2):
        a, b = points[i], points[j]
        outside, d = squarefree_part(a.radius2 * b.radius2)
        minors[i, j] = (d, outside * (a.xcoef * b.ycoef - a.ycoef * b.xcoef))

    # A line meets a sphere at most twice, so every triple here is noncollinear.
    sizes = {triple: 3 for triple in combinations(range(len(points)), 3)}
    for i, j, k, l in combinations(range(len(points)), 4):
        zi, zj, zk, zl = (points[t].z for t in (i, j, k, l))
        # Laplace expansion of det[x,y,z,1] along the first two columns.
        terms = (((i, j), zk - zl), ((i, k), zl - zj), ((i, l), zj - zk),
                 ((j, k), zi - zl), ((j, l), zk - zi), ((k, l), zi - zj))
        coefficients = defaultdict(int)
        for pair, height_difference in terms:
            d, minor = minors[pair]
            coefficients[d] += minor * height_difference
        # Distinct squarefree radicals are linearly independent over Q.
        if not any(coefficients.values()):
            for triple in combinations((i, j, k, l), 3):
                sizes[triple] += 1
    return sizes


def layered_geometry():
    h, length, u = 3, 1200, 6
    lo, hi, bmax = (length + 2) // 3, length // 2, length // (4 * h)
    directions = ((2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1))
    require(len(set(directions)) == u and all(x*x + 3*y*y == 4 for x, y in directions),
            "six distinct Euclidean unit directions")
    points = [Point(x, y, z, r) for z in range(1, h + 1) for r in range(1, length + 1)
              for x, y in directions]
    require(len(set(points)) == h * u * length, "distinct layered point set")
    count = 0
    for a, b in product(range(lo, hi + 1), range(1, bmax + 1)):
        require(4 * a + b*b > 0, "positive sphere radius")
        for j in range(1, h + 1):
            require(1 <= a + b*j - j*j <= length, "section radius in the construction")
        count += 1
    require(count == 20100, "number of distinct spheres")

    sample = list(product((lo, hi), (1, bmax)))
    sample.extend((lo + 1 + i * (hi - lo - 2) // 15, 2 + (29 * i + 13) % (bmax - 2))
                  for i in range(16))
    require(len(set(sample)) == 20, "distinct sampled spheres")
    maxima = []
    for a, b in sample:
        # Test the original sphere equation at every point, multiplied by four.
        selected = [p for p in points if p.radius2 * (p.xcoef**2 + 3 * p.ycoef**2)
                    == 4 * (a + b * p.z - p.z**2)]
        require(len(selected) == h * u, "exact sphere incidence count")
        sizes = plane_counts(selected)
        require(len(sizes) == comb(h * u, 3), "all circle triples")
        require(max(sizes.values()) == u and min(sizes.values()) >= 3, "circle populations")
        # All triples from one layer attain the upper bound.
        for triple, size in sizes.items():
            if len({selected[i].z for i in triple}) == 1:
                require(size == u, "horizontal section")
        maxima.append(max(sizes.values()))
    return {"h": h, "L": length, "u": u, "m": len(points), "k": h * u,
            "K": count, "sample_spheres_a_b": sample,
            "point_membership_tests": len(sample) * len(points),
            "triples_per_sphere": comb(h * u, 3),
            "triples_total": len(sample) * comb(h * u, 3),
            "four_point_determinants": len(sample) * comb(h * u, 4),
            "maximum_circle_populations": maxima}


def main():
    report = {
        "unit_distance_exponents": unit_distance_exponents(),
        "surface_and_query_tree": surface_and_tree(),
        "rich_sphere_estimates": sphere_estimates(),
        "sharpness": sharpness(),
        "layered_geometry": layered_geometry(),
        "status": "PASS",
    }
    target = Path(__file__).resolve().parents[1] / "verification" / "summary.json"
    target.parent.mkdir(exist_ok=True)
    payload = json.dumps(report, sort_keys=True, indent=2) + "\n"
    if not target.exists() or target.read_text(encoding="utf-8") != payload:
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=target.parent, delete=False) as out:
            out.write(payload)
            temporary = out.name
        os.replace(temporary, target)
    print("PASS. Six active costs, exact dual certificate, cell and survivor bounds,")
    print("sharpness gaps, and 16,320 circle triples on 20 spheres.")
    print("Results in verification/summary.json")


if __name__ == "__main__":
    main()
