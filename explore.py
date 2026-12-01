#!/usr/bin/env python3
"""Reproduce the exact arithmetic and independent finite-horizon audits for this manuscript.

No Monte Carlo estimates are used as infinite-time evidence. Python >= 3.9,
standard library only. Output: checks.json. Run: python3 explore.py
"""
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import json
import random

getcontext().prec = 75
R = F(97, 100)
ETA = F(1, 40)


def dec(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def kernels(d):
    nn = []
    for j in range(d):
        for sign in (-1, 1):
            z = [0] * d
            z[j] = sign
            nn.append(tuple(z))
    e2 = (0, 1) + (0,) * (d - 2)
    two_e1 = (2,) + (0,) * (d - 1)
    red = {z: R if z == e2 else F(3, 100 * (2*d-1)) for z in nn}
    blue = {z: F(1, 5*d) for z in nn}
    blue[two_e1] = F(3, 5)
    return red, blue


def poly_add(a, b):
    out = [F(0)] * max(len(a), len(b))
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    while len(out) > 1 and not out[-1]:
        out.pop()
    return out


def bernstein_term(h, k, scale):
    # Expand scale * p**k * (1-p)**(h-k) exactly.
    out = [F(0)] * (h+1)
    for j in range(h-k+1):
        out[k+j] = scale * comb(h-k, j) * (-1)**j
    return out


def poly_eval(a, p):
    value = F(0)
    for c in reversed(a):
        value = value*p+c
    return value


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def color_arrivals(sites, arrivals, tie):
    new_sites = dict(sites)
    colors_at = {}
    for x, col in arrivals:
        colors_at.setdefault(x, set()).add(col)
    for x, colors in colors_at.items():
        if x not in new_sites:
            new_sites[x] = next(iter(colors)) if len(colors) == 1 else tie
    return new_sites


def exact_first_step(tie):
    """Enumerate every move and every eligible conversion of all four children."""
    red, blue = kernels(2)
    metrics = {k: [F(0)] for k in
               ('total', 'no_blue_particles', 'only_initial_blue_site', 'cylinder_E1')}
    direct = {p: {k: F(0) for k in metrics}
              for p in (F(0), F(1, 6), F(1, 2), F(1))}
    scenarios = 0
    for moves in product(red, red, blue, blue):
        spatial = red[moves[0]]*red[moves[1]]*blue[moves[2]]*blue[moves[3]]
        arrivals = [(moves[0], 'r'), (moves[1], 'r'),
                    (add((1, 0), moves[2]), 'b'), (add((1, 0), moves[3]), 'b')]
        sites = color_arrivals({(0, 0): 'r', (1, 0): 'b'}, arrivals, tie)
        eligible = [i for i, (x, c) in enumerate(arrivals) if sites[x] != c]
        h = len(eligible)
        for flips in product((0, 1), repeat=h):
            colors = [col for x, col in arrivals]
            for i, flip in zip(eligible, flips):
                if flip:
                    colors[i] = sites[arrivals[i][0]]
            k = sum(flips)
            flags = {'total': True,
                     'no_blue_particles': 'b' not in colors,
                     'only_initial_blue_site': sum(c == 'b' for c in sites.values()) == 1,
                     'cylinder_E1': moves[:2] == ((0, 1), (0, 1))
                         and moves[2:] == ((-1, 0), (-1, 0)) and 'b' not in colors}
            term = bernstein_term(h, k, spatial)
            for metric, flag in flags.items():
                if flag:
                    metrics[metric] = poly_add(metrics[metric], term)
                    for p in direct:
                        direct[p][metric] += spatial*p**k*(1-p)**(h-k)
            scenarios += 1
    assert metrics['total'] == [F(1)]
    assert metrics['cylinder_E1'] == [F(0), F(0), R**2/F(100)]
    for p, values in direct.items():
        for metric, value in values.items():
            assert value == poly_eval(metrics[metric], p)
    # Independent deterministic update for the second part of the cylinder.
    parents = [(0, 0), (0, 0), (0, 1), (0, 1)]
    arrivals2 = [(add(x, (0, 1)), 'r') for x in parents for _ in range(2)]
    assert Counter(x for x, c in arrivals2) == {(0, 1): 4, (0, 2): 4}
    sites2 = color_arrivals({(0, 0): 'r', (1, 0): 'b', (0, 1): 'r'}, arrivals2, tie)
    assert [x for x in sites2 if sites2[x] == 'b'] == [(1, 0)]
    assert sum(1 for _ in arrivals2) == 8
    cylinder = [c*R**8 for c in metrics['cylinder_E1']]
    assert cylinder == [F(0), F(0), R**10/F(100)]
    return {'enumerated_outcomes': scenarios,
            'polynomial_coefficients_ascending': {k: list(map(str, v)) for k, v in metrics.items()},
            'two_step_cylinder_coefficient': str(cylinder[2])}


def finite_avoidance(d, horizon=60):
    """An independent exact recursion for the projected binary red forest.

    This computes finite-time avoidance, an upper bound on infinite-time
    avoidance. Decimal evaluation is only a diagnostic, not an infinite proof.
    """
    a = dec(F(3, 100*(2*d-1)))
    r = dec(R)
    stay = (2*d-2)*a

    @lru_cache(None)
    def avoid(t, height):
        if height <= 0:
            return Decimal(0)
        if t == 0 or height > t:
            return Decimal(1)
        return (a*avoid(t-1, height-1) + stay*avoid(t-1, height)
                + r*avoid(t-1, height+1))**2

    out = {}
    previous = Decimal(1)
    for t in (0, 1, 2, 5, 10, 20, horizon):
        v = avoid(t, 1)**4 * avoid(t, 2)**4
        assert dec(F(359, 400)) <= v <= previous
        previous = v
        out[str(t)] = str(v)
    return out


def survival_check(a):
    """Compare a pgf iteration with its solved extinction root."""
    root = F(1) if a <= F(1, 2) else ((1-a)/a)**2
    assert (1-a+a*root)**2 == root
    if a != F(1, 2):
        q = Decimal(0)
        ad = dec(a)
        for _ in range(2000):
            q = (1-ad+ad*q)**2
        assert abs(q-dec(root)) < Decimal('1e-40')
    else:
        q = Decimal(0)
        for _ in range(2000):
            q = ((1+q)/2)**2
        assert Decimal('0.99') < q < 1
    return {'retention': str(a), 'extinction_root': str(root),
            'pgf_iterate_2000': str(q)}


def random_envelope_audit():
    """Stress the deterministic envelope with actual spatial conversions.

    These are finite-time invariant tests, not estimates of q_d(p).
    """
    rng = random.Random(317533)
    def draw(k):
        z, weights = zip(*k.items())
        return rng.choices(z, weights=[float(w) for w in weights])[0]
    steps = 0
    max_gap = -10**9
    for d, p, tie, trial in product((2, 3), (0, 0.01, 1/6, 0.4, 0.5, 1), ('r', 'b'), range(8)):
        kr, kb = kernels(d)
        origin = (0,)*d
        e1 = (1,)+(0,)*(d-1)
        sites = {origin: 'r', e1: 'b'}
        particles = [(origin, 'r'), (e1, 'b')]
        for t in range(1, 9):
            arrivals = [(add(x, draw(kr if col == 'r' else kb)), col)
                        for x, col in particles for _ in range(2)]
            sites = color_arrivals(sites, arrivals, tie)
            particles = [(x, sites[x] if sites[x] != c and rng.random() < p else c)
                         for x, c in arrivals]
            for x, c in particles:
                if c == 'r':
                    max_gap = max(max_gap, x[0]-t)
                    assert x[0] <= t
            assert all(x[0] <= t for x, c in sites.items() if c == 'r')
            steps += 1
    return {'seed': 317533, 'runs': 192, 'generation_updates': steps,
            'largest_red_particle_x1_minus_time': max_gap,
            'purpose': 'finite-time invariant stress test only'}


def main():
    output = {'arithmetic': {}, 'one_step': {}, 'finite_avoidance': {}}
    for d in (2, 3, 4, 10, 1000):
        red, blue = kernels(d)
        assert sum(red.values()) == sum(blue.values()) == 1
        assert min(red.values()) > 0 and min(blue.values()) > 0
        assert sum(prob*z[0] for z, prob in blue.items()) == F(6, 5)
        rho = max(z[0] for z in red)
        advantage = 2*sum(prob for z, prob in blue.items() if z[0] > rho)
        assert rho == 1 and advantage == F(6, 5)
        assert 1-1/advantage == F(1, 6)
        alpha_direct = 2*sum(prob*ETA**z[1] for z, prob in red.items())
        alpha_formula = F(97, 2000)+F(3*(2*d+38), 50*(2*d-1))
        assert alpha_direct == alpha_formula <= F(1777, 2000) < 1
        # Algebraic identity proving the dimension-uniform inequality.
        assert F(1777, 2000)-alpha_direct == F(39*(d-2), 25*(2*d-1))
        assert 4*ETA+4*ETA**2 == F(41, 400)
        c = F(359, 10000*d*d)*R**10
        cylinder_coeff = R**2*F(1, 5*d)**2*R**8
        assert cylinder_coeff*F(359, 400) == c
        for p in [F(i, 1000) for i in range(1001)] + [F(1, 6), F(2, 5), F(1, 2)]:
            lower = F(5, 9)
            if p < F(1, 2):
                lower = max(lower, 1-(p/(1-p))**2)
            upper = 1-c*p*p
            assert 0 < lower <= upper <= 1
            if p:
                assert upper < 1
            else:
                assert lower == upper == 1
        output['arithmetic'][str(d)] = {'alpha': str(alpha_direct), 'c_exact': str(c),
                                         'c_decimal': str(dec(c)), 'advantage': str(advantage)}
    assert 1-(F(2, 5)/(1-F(2, 5)))**2 == F(5, 9)
    output['survival'] = [survival_check(a) for a in (F(0), F(1, 4), F(1, 2), F(3, 5), F(3, 4), F(1))]
    for tie in ('r', 'b'):
        output['one_step'][tie] = exact_first_step(tie)
    for d in (2, 3, 10):
        output['finite_avoidance'][str(d)] = finite_avoidance(d)
    output['envelope_audit'] = random_envelope_audit()
    output['status'] = 'ALL_CHECKS_PASSED; infinite-time claims require the proofs in main.tex'
    Path('checks.json').write_text(json.dumps(output, indent=2)+'\n')
    print(output['status'])
    print('d=2: c =', output['arithmetic']['2']['c_decimal'])
    print('Exact one-step probabilities and all diagnostics saved to checks.json')


if __name__ == '__main__':
    main()
