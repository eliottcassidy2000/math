"""Verify the trace observations on the quadratic algebra and the Collatz clocks."""
from math import lcm

from sympy import Matrix, expand, eye, n_order, symbols

S, P, c, b, d, e = symbols("S P c b d e")
t = Matrix([[0, -P], [1, S]])
f = c * eye(2) + b * t + e * t**2
measurements = Matrix([f.trace(), (t*f).trace(), d, e])
assert expand(measurements.jacobian([c, b, d, e]).det()) == S**2 - 4*P
repaired = Matrix([measurements[0], f[1, 0], d, e])
assert expand(repaired.jacobian([c, b, d, e]).det()) == 2
primes = (5, 11, 29, 43, 53, 107, 109, 131, 149, 173, 179)
orders = [int(n_order(2, p)) for p in primes]
assert orders == [4, 10, 28, 14, 52, 106, 36, 130, 148, 172, 178]
assert lcm(*orders) == 122927755860
print("Trace discriminant, derivative recovery, and eleven Collatz clock periods verified.")
