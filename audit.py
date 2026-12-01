#!/usr/bin/env python3
"""Separate audit formulation; does not import explore.py.

Requires SymPy for symbolic algebra. Also uses exact rational first-hit
recursions, rather than the stopped-weight argument in main.tex.
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import json
import re
import sympy as S


def main():
    d, p, s = S.symbols('d p s', real=True)
    r = S.Rational(97, 100)
    a = S.Rational(3, 100)/(2*d-1)
    b = 1/(5*d)
    eta = S.Rational(1, 40)
    alpha = 2*(r*eta+a/eta+(2*d-2)*a)
    deficit = S.factor(S.Rational(1777, 2000)-alpha)
    assert S.simplify(deficit-39*(d-2)/(25*(2*d-1))) == 0
    c = S.factor(r**(2+8)*b**2*(1-4*eta-4*eta**2))
    assert S.simplify(c-359*r**10/(10000*d**2)) == 0
    assert c.subs(d, 2) == S.Rational('0.00661838153888198113789775')
    roots = S.solve((p+(1-p)*s)**2-s, s)
    assert len(roots) == 2
    assert all(any(S.simplify(root-target) == 0 for root in roots)
               for target in (S.Integer(1), p**2/(p-1)**2))
    fast_roots = S.solve((S.Rational(2, 5)+S.Rational(3, 5)*s)**2-s, s)
    assert set(fast_roots) == {S.Rational(4, 9), S.Integer(1)}
    assert S.limit((p/(1-p))**2/p**2, p, 0, dir='+') == 1
    assert set(S.solve(1-(p/(1-p))**2-S.Rational(5, 9), p)) == {S.Rational(2, 5), S.Integer(-2)}

    # Exact first-hit probabilities. A hit is detected via nonlinear pgf
    # recursion; eta**height is checked as a supersolution for all generations
    # by the symbolic alpha inequality above, and explicitly through time 8.
    rational_recursions = {}
    for dimension in (2, 3, 10):
        down = Q(3, 100*(2*dimension-1))
        up = Q(97, 100)
        zero = 1-up-down

        @lru_cache(None)
        def hit(t, height):
            if height == 0:
                return Q(1)
            if t == 0 or height > t:
                return Q(0)
            one_child = (down*hit(t-1, height-1) + zero*hit(t-1, height)
                         + up*hit(t-1, height+1))
            return 2*one_child-one_child**2

        for t in range(9):
            for h in range(1, 11):
                assert 0 <= hit(t, h) <= Q(1, 40)**h
            forest_avoid = (1-hit(t, 1))**4*(1-hit(t, 2))**4
            assert forest_avoid >= Q(359, 400)
        rational_recursions[str(dimension)] = {
            'horizon': 8, 'forest_avoid_decimal': float(forest_avoid),
            'comparison': 'exact rational recursion >= 359/400'}

    checks = json.loads(Path('checks.json').read_text())
    for dimension, record in checks['arithmetic'].items():
        assert S.Rational(record['alpha']) == alpha.subs(d, int(dimension))
        assert S.Rational(record['c_exact']) == c.subs(d, int(dimension))
    # A direct factorization of one-step particle loss independently checks
    # the outcome enumerator. This event is explicitly not absorbing.
    one_step = S.Poly((p/S.Integer(10))**2*(1-p/100)**2, p)
    expected_coeffs = [str(Q(one_step.nth(i))) for i in range(5)]
    for tie in ('r', 'b'):
        actual = checks['one_step'][tie]['polynomial_coefficients_ascending']['no_blue_particles']
        assert actual == expected_coeffs

    tex = Path('main.tex').read_text()
    # Structural checks are not a replacement for a TeX engine.
    stack = []
    for kind, env in re.findall(r'\\(begin|end)\{([^}]+)\}', tex):
        if kind == 'begin':
            stack.append(env)
        else:
            assert stack and stack.pop() == env, env
    assert not stack
    labels = re.findall(r'\\label\{([^}]+)\}', tex)
    assert len(labels) == len(set(labels))
    assert set(re.findall(r'\\(?:eqref|ref)\{([^}]+)\}', tex)) <= set(labels)
    assert {key for group in re.findall(r'\\cite\{([^}]+)\}', tex) for key in group.split(',')} <= set(re.findall(r'\\bibitem\{([^}]+)\}', tex))
    balance = 0
    for match in re.finditer(r'(?<!\\)[{}]', tex):
        balance += 1 if match.group() == '{' else -1
        assert balance >= 0
    assert balance == 0
    assert len(tex.split('$')) % 2 == 1
    out = {'status': 'INDEPENDENT_FORMULATION_CHECKS_PASSED',
           'alpha_deficit': str(deficit), 'c_d': str(c),
           'exact_first_hit_checks': rational_recursions,
           'tex': 'structural source checks passed; compiled PDF checked separately',
           'limitation': 'same author, separate formulations; no external referee or proof assistant'}
    Path('audit_checks.json').write_text(json.dumps(out, indent=2)+'\n')
    print(out['status'])
    print(out['tex'])


if __name__ == '__main__':
    main()
