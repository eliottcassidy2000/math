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


def cyclic_37_power(exponent, modulus):
    def normalize(terms):
        cyclic = [0]*37
        for i, a in enumerate(terms):
            cyclic[i % 37] += a
        return [(a-cyclic[-1]) % modulus for a in cyclic[:-1]]

    def multiply(left, right):
        terms = [0]*71
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                terms[i+j] += a*b
        return normalize(terms)

    result = normalize([1])
    base = normalize([0,1]+[0]*34+[1])
    while exponent:
        if exponent & 1:
            result = multiply(result,base)
        base = multiply(base,base)
        exponent >>= 1
    return result


def precision_check():
    phase = cyclic_37_power(87381,4)
    error = [(a-int(i==0)) % 4 for i,a in enumerate(phase)]
    assert all(a in (0,2) for a in error)
    error_mask = sum((a//2) << i for i,a in enumerate(error))
    assert error_mask == 0xccccccccc
    for k in range(1,8):
        modulus = 1 << k
        t = (1 << (k-1))*pow(1 << (k-1),-1,19)
        word = cyclic_37_power(4599*t,modulus)
        assert [a % 2 for a in word] == cyclic_37_power(4599,2)
        assert cyclic_37_power(4599*t*19,modulus)==[1]+[0]*35
    print('mod-four carry',hex(error_mask),'precision clock checked through seven bits')


if __name__ == '__main__':
    precision_check()
