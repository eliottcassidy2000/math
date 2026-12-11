"""Certify the shortest directed and unoriented temporal 19-clocks."""
from math import prod
from polar_lifts import power


def order_two(modulus):
    v = 2 % modulus
    count = 1
    while v != 1:
        v = 2*v % modulus
        count += 1
    return count


def certify_order(value, order, primes, modulus):
    assert power(value, order, modulus) == 1
    assert all(power(value, order//p, modulus) != 1 for p in primes)


def main():
    assert [order_two(p) for p in (19,37,61)] == [18,36,60]
    modulus = (1 << 37)-1  # irreducible Phi_37
    xi = 2
    step = xi ^ power(xi,36,modulus)
    order = 87381
    assert order == prod((9,7,19,73))
    certify_order(step,order,(3,7,19,73),modulus)
    tick = order//19
    phase = power(step,tick,modulus)
    assert tick == 4599 and power(phase,19,modulus)==1 and phase!=1
    phases = {}
    for i in range(1,37):
        reading = power(power(xi,i,modulus)^power(xi,37-i,modulus),tick,modulus)
        phases[i] = next(e for e in range(1,19) if power(phase,e,modulus)==reading)
    assert sorted(phases.values()) == sorted(list(range(1,19))*2)
    assert all(phases[i]==phases[37-i] for i in phases)
    assert all(phases[17*i%37]==14*phases[i]%19 for i in phases)
    print('native Rule 90 order',order,'minimum strobe',tick,
          'eigenphase',hex(phase),'37->19 map', [phases[i] for i in range(1,19)])


if __name__ == '__main__':
    main()
