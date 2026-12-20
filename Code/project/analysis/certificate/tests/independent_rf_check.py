import csv
import json
import platform
from pathlib import Path


def damage(v, exponent):
    unique = []
    for x in v:
        if not unique or x != unique[-1]:
            unique.append(x)
    if len(unique) < 2:
        return 0.0
    reversals = [unique[0]] + [
        unique[i] for i in range(1, len(unique)-1)
        if (unique[i]-unique[i-1]) * (unique[i+1]-unique[i]) < 0
    ] + [unique[-1]]
    stack, result = [], 0.0
    for x in reversals:
        stack.append(x)
        while len(stack) >= 3:
            older = abs(stack[-2]-stack[-3])
            newer = abs(stack[-1]-stack[-2])
            if older > newer:
                break
            if len(stack) == 3:
                result += 0.5*older**exponent
                del stack[0]
            else:
                result += older**exponent
                del stack[-3:-1]
    result += sum(0.5*abs(b-a)**exponent for a, b in zip(stack, stack[1:]))
    return result


root = Path(__file__).resolve().parents[1]
errors = []
with (root / "results/matlab_integer_rf_reference.csv").open() as f:
    for row in csv.reader(f):
        numbers = list(map(float, row))
        errors.extend(abs(damage(numbers[:5], m)**(1/m)-numbers[5+j])
                      for j, m in enumerate([3, 5]))
result = {
    "status": "PASS_INDEPENDENT_PYTHON_COMPARISON",
    "python_version": platform.python_version(),
    "cases": len(errors)//2,
    "exponents": [3, 5],
    "max_absolute_root_difference": max(errors),
    "comparison_tolerance": 1e-12,
    "independent_algorithm": "three-point stack with retained residual half cycles",
    "reference": "actual MATLAB R2024b rainflow outputs, integer signals",
}
assert max(errors) < result["comparison_tolerance"]
(root / "results/independent_rf_check.json").write_text(
    json.dumps(result, indent=2), encoding="utf-8")
print(json.dumps(result, indent=2))
