"""Exact source-colour census and local arithmetic for ordinary signed Collatz."""
from collections import Counter
from math import gcd, isqrt


def step(x):
    return 3*x + 1 if x % 2 else x//2


def table(x):
    return abs(4*x + 1)


def star(x, y):
    return x + y + 4*x*y


def sieve(limit):
    primes = bytearray(b'\x01')*(limit+1)
    primes[:2] = b'\x00\x00'
    for p in range(2, isqrt(limit)+1):
        if primes[p]:
            primes[p*p::p] = bytes((limit-p*p)//p+1)
    return primes


def inverse_tree(x, depth):
    tree = {"": x}
    for level in range(depth):
        for word, y in list(tree.items()):
            if len(word) != level:
                continue
            tree[word+'E'] = 2*y
            if y % 6 == 4:
                tree[word+'O'] = (y-1)//3
    return tree


def twin_copy(radius, depth, prime):
    # On n = radius + 6**(depth+1)*j every named inverse site is affine in j.
    phase = 6**(depth+1)
    j, modulus = 0, 1
    witnesses = []
    factors = iter(i for i in range(5, len(prime)) if prime[i])
    for sign in (-1, 1):
        base = inverse_tree(sign*radius, depth)
        other = inverse_tree(sign*(radius+phase), depth)
        assert base.keys() == other.keys()
        for word, x in base.items():
            ell = next(factors)
            a,b = 4*(other[word]-x),4*x+1
            target = (-b*pow(a,-1,ell)) % ell
            j += modulus*((target-j)*pow(modulus,-1,ell) % ell)
            modulus *= ell
            witnesses.append((sign, word, ell))
    n = radius + phase*(j+modulus)
    copies = {sign: inverse_tree(sign*n,depth) for sign in (-1,1)}
    for sign, word, ell in witnesses:
        m = table(copies[sign][word])
        assert m > ell and m % ell == 0
    return n


def factor_chords(radius, prime):
    trial = [p for p in range(3,isqrt(4*radius+1)+1) if prime[p]]
    sites = len(trial)+3
    reflect = lambda pair: (sites-1-pair[1], sites-1-pair[0])
    left = [(0,i+2) for i in range(len(trial))]
    right = [reflect(chord) for chord in left]
    assert set(left).isdisjoint(right)
    for n in range(1,radius+1):
        support = set()
        for x, chords in [(-n,left),(n,right)]:
            m = table(x)
            support.update(c for c,p in zip(chords,trial) if p<m and gcd(p,m)>1)
        assert (support == {reflect(c) for c in support}) == bool(prime[table(n)] and prime[table(-n)])


def tests():
    prime = sieve(11_000_000)
    assert [x for x in range(1,12) if not prime[table(x)]] == [2,5,6,8,11]
    assert [x for x in range(1,12) if not prime[table(-x)]] == [4,7,9,10]
    words = {1:'PPC', -1:'PP', -5:'PCCPC', -17:'PPCCCPCCCPPCPCPCPC'}
    for start, word in words.items():
        x = start
        visited = []
        for symbol in word:
            assert bool(prime[table(x)]) == (symbol == 'P')
            assert x not in visited
            visited.append(x)
            x = step(x)
        assert x == start
    assert star(star(star(-1,1),4),64) == -16384
    assert prime[65537] and table(-16384) == 3*5*17*257
    for radius in range(1,301):
        left = sum(abs(step(-n))>radius for n in range(1,radius+1))
        right = sum(step(n)>radius for n in range(1,radius+1))
        assert right-left == int(radius%6 in (2,3))
    for x in range(-500,501):
        assert gcd(table(x),table(step(x))) == 1
        if x % 2:
            assert 4*step(step(x))+1 == 3*(2*x+1)
        for z in range(-32,33):
            assert table(star(x,z)) == table(x)*table(z)
            if not z:
                continue
            a,b = x,star(x,z)
            halves = 0
            while a%2 == b%2:
                halves += a%2 == 0
                a,b = step(a),step(b)
            assert halves == (abs(z)&-abs(z)).bit_length()-1
    for x in range(-80,81):
        for z in range(8,65,8):
            u,v = x,star(x,z)
            h,carry = 0,0
            while u%2 == v%2:
                if u%2:
                    carry = 3*carry+2*(2**h)
                else:
                    carry += 2**h
                    h += 1
                u,v = step(u),step(v)
                assert (v-star(u,z))*2**h == -z*carry
    for sign in (-1,1):
        assert all(not prime[table(v)] for v in inverse_tree(sign*328,3).values())
    assert sum(len(set(inverse_tree(sign*328,3).values())) for sign in (-1,1)) == 14
    for n in (1,2,4,17,52,328):
        twin_copy(n,4,prime)
    factor_chords(1000,prime)
    for k in range(-500,501):
        y,u,v = 6*k+4, 2*k+1, 12*k+8
        assert step(u) == step(v) == y and not prime[table(v)]
    assert all(prime[table(41475*2**j)] for j in range(7))


def census(radius):
    prime = sieve(12*radius+5)
    shells = Counter((prime[table(-n)],prime[table(n)]) for n in range(1,radius+1))
    print('radius',radius,'twin (negative,positive) status, 1=prime:', sorted(shells.items()))
    for sign in (-1,1):
        path_lengths = Counter()
        longest = []
        # Maximal runs of prime sites, both ends restricted to |x| <= radius.
        # The last outgoing arc of each prime site still has prime colour.
        def inside(x):
            return 0 < sign*x <= radius and prime[table(x)]
        for n in range(1,radius+1):
            x = sign*n
            if not inside(x) or inside(2*x):
                continue
            if x % 6 == 4 and inside((x-1)//3):
                continue
            run = []
            while inside(x):
                run.append(x)
                x = step(x)
            path_lengths[len(run)] += 1
            if len(run)>len(longest):
                longest = run
        cycle = 2 if sign < 0 else 0
        assert sum(k*v for k,v in path_lengths.items())+cycle == sum(
            prime[table(sign*n)] for n in range(1,radius+1))
        print('sign',sign,'prime-site path lengths',sorted(path_lengths.items()),
              'cycle sites',cycle,'first longest',longest)


if __name__ == '__main__':
    tests()
    census(1_000_000)
