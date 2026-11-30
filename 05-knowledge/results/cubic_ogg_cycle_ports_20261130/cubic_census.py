"""Build the two projective orbit lists and run the exact PARI local checks."""
from itertools import product
from pathlib import Path
import subprocess


def normalized(vector, prime):
    unit = next(x for x in vector if x % prime)
    inv = pow(unit, -1, prime)
    return tuple(x * inv % prime for x in vector)


def projective_points(length, prime):
    for first in range(length):
        for tail in product(range(prime), repeat=length - first - 1):
            yield (0,) * first + (1,) + tail


def charts(quartet):
    """Coefficients of a cubic after translation, inversion, and scaling by 2."""
    a, b, c, d = quartet
    return ((a+b+c+d, b+2*c+3*d, c+3*d, d), (d, c, b, a), (a, 2*b, 4*c, 8*d))


def cubic_generators(pair):
    for numerator, denominator in zip(charts(pair[:4]), charts(pair[4:])):
        yield normalized(numerator + denominator, 5)


def convolution(a, b):
    values = [0] * (len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            values[i+j] += u*v
    return values


def cubic_powers(q):
    powers = [[1]]
    for _ in range(3):
        powers.append(convolution(q, powers[-1]))
    return powers


def marked_generator():
    """Use (u+8)/(4u+1), of order 54 on the F53 coordinate line."""
    p = 53
    cycle, u = set(), 0
    while u not in cycle:
        cycle.add(u)
        if u == p:
            u = pow(4, -1, p)
        elif (4*u+1) % p == 0:
            u = p
        else:
            u = (u+8) * pow(4*u+1, -1, p) % p
    assert len(cycle) == 54 and u == 0
    numerator, denominator = cubic_powers([8, 1]), cubic_powers([1, 4])
    images = [convolution(numerator[i], denominator[3-i]) for i in range(4)]

    def apply(q):
        yield normalized([sum(q[i]*images[i][j] for i in range(4)) for j in range(4)], p)
    return apply


def representatives(length, p, generators):
    seen, result = set(), []
    for point in projective_points(length, p):
        if point in seen:
            continue
        orbit = [point]
        seen.add(point)
        size = 0
        while orbit:
            w = orbit.pop()
            size += 1
            for new in generators(w):
                if new not in seen:
                    seen.add(new)
                    orbit.append(new)
        result.append(list(point) + [size])
    assert len(seen) == sum(p**i for i in range(length))
    return result


if __name__ == "__main__":
    five = representatives(8, 5, cubic_generators)
    fifty_three = representatives(4, 53, marked_generator())
    assert len(fifty_three) == 2812
    script = f"five={five};\nfiftythree={fifty_three};\n"
    script += Path(__file__).with_name("cubic_census.gp").read_text()
    result = subprocess.run(["gp", "-s", "256M", "-fq"], input=script,
                            text=True, capture_output=True, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    print(result.stdout.strip())
