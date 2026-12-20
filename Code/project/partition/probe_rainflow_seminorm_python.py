import itertools
import json
import platform
import random
import sys
import time
from pathlib import Path


def rf(v, m, half=True):
    a = []
    for t in v:
        if not a or t != a[-1]:
            a.append(float(t))
    if len(a) < 2:
        return 0.0
    x = [a[0]] + [a[i] for i in range(1, len(a)-1)
                     if (a[i]-a[i-1])*(a[i+1]-a[i]) < 0] + [a[-1]]
    stack, damage = [], 0.0
    for t in x:
        stack.append(t)
        while len(stack) >= 3:
            old = abs(stack[-2]-stack[-3])
            new = abs(stack[-1]-stack[-2])
            if old > new:
                break
            if len(stack) == 3:
                if half:
                    damage += 0.5*old**m
                del stack[0]
            else:
                damage += old**m
                del stack[-3:-1]
    if half:
        damage += sum(0.5*abs(b-a)**m for a,b in zip(stack,stack[1:]))
    return damage


def main():
    started = time.perf_counter()
    sequences = list(itertools.product((-1, 0, 1), repeat=5))
    exponents = (1, 2, 3, 5)
    violations = {str(m): 0 for m in exponents}
    worst = {str(m): float('-inf') for m in exponents}
    n = 0
    for x in sequences:
        for y in sequences:
            z = [a+b for a,b in zip(x,y)]
            for m in exponents:
                gap = rf(z,m)**(1/m) - rf(x,m)**(1/m) - rf(y,m)**(1/m)
                worst[str(m)] = max(worst[str(m)], gap)
                violations[str(m)] += int(gap > 1e-10)
            n += 1
    rng = random.Random(20261017)
    convex_violations = {str(m): 0 for m in exponents}
    for _ in range(2000):
        length = rng.randrange(3,65)
        x = [rng.uniform(-3,3) for _ in range(length)]
        y = [rng.uniform(-3,3) for _ in range(length)]
        weight = rng.random()
        for m in exponents:
            lhs = rf([weight*a+(1-weight)*b for a,b in zip(x,y)],m)
            rhs = weight*rf(x,m)+(1-weight)*rf(y,m)
            convex_violations[str(m)] += int(lhs > rhs+1e-9)
    x = [0,3,3,4,4]
    y = [0,0,-2,-2,-4]
    z = [a+b for a,b in zip(x,y)]
    result = {
        'status': 'PASS_BOUNDED_PROBE',
        'algorithm': 'Independent three-point stack with residual half cycles',
        'scope': 'Synthetic mathematical checks only; no project load or FE data; not MATLAB execution or proof',
        'python_version': platform.python_version(),
        'python_executable': sys.executable,
        'seed': 20261017,
        'exhaustive_pairs_length5_ternary': n,
        'exponents': exponents,
        'triangle_checks': n*len(exponents),
        'triangle_violations': violations,
        'max_triangle_gap': worst,
        'triangle_tolerance_absolute': 1e-10,
        'random_convex_pairs': 2000,
        'random_convex_checks': 2000*len(exponents),
        'random_convex_violations': convex_violations,
        'convexity_tolerance_absolute': 1e-9,
        'discard_residual_counterexample': {
            'x': x, 'y': y, 'sum': z, 'm': 3,
            'fullonly_D': [rf(s,3,False) for s in (x,y,z)],
            'withhalf_D': [rf(s,3,True) for s in (x,y,z)],
        },
        'elapsed_seconds': time.perf_counter()-started,
    }
    if sum(violations.values()) or sum(convex_violations.values()):
        result['status'] = 'FAIL'
    output = Path(__file__).with_name('python_seminorm_probe_results.json')
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if result['status'] == 'FAIL':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
