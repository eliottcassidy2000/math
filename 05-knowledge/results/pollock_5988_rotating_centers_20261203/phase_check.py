"""Check the ABC return clock, 23-adic tangents, and the 759-point actions."""
from collections import Counter
from math import isqrt


def stripe():
    word = 'C'
    rules = {'C': 'CA', 'A': 'B', 'B': 'CA'}
    for _ in range(23):
        word = ''.join(rules[c] for c in word)
    sites = [i for i, c in enumerate(word) if c=='C']
    long = 0
    for r,(a,b) in enumerate(zip(sites,sites[1:]),1):
        part = word[a:b]
        assert part in ('CAB','CA')
        long += part=='CAB'
        n = r+1
        assert long == (isqrt(5*n*n)-n)//2
        assert b == 2*r+long


def cycles(action, domain):
    remaining = set(domain)
    result = []
    while remaining:
        start = min(remaining)
        x = start
        cycle = []
        while x in remaining:
            remaining.remove(x)
            cycle.append(x)
            x = action(x)
        assert x==start
        result.append(cycle)
    return result


def valuations():
    def v23(n):
        count = 0
        while n and n%23==0:
            n//=23
            count+=1
        return count
    assert v23(3**11-2**11)==2 and v23(35**11-8**11)==1
    for m in range(1,550):
        assert v23(35**m-12**m)==1+v23(m)


def shell():
    phases = (-7,5,-1)
    for k in (2,3):
        modulus = 23**k
        inverse = pow(4,-1,modulus)
        def step(x):
            return (x*x-29)*inverse%modulus
        points = [x for x in range(modulus) if any((x-r)%23==0 for r in phases)]
        orbits = cycles(step,points)
        assert Counter(map(len,orbits))==({3:1,33:2} if k==2 else {3:1,33:2,759:2})
        if k!=3:
            continue
        for orbit in orbits:
            if len(orbit)!=759:
                continue
            offsets = {x:i for i,x in enumerate(orbit)}
            def translate(x,j=1):
                return (x+j*529)%modulus
            def complement(x,j=1):
                return orbit[(offsets[x]+69*j)%759]
            for x in orbit:
                assert translate(x) in offsets
                assert complement(translate(x))==translate(complement(x),13)
            for r in phases:
                orbit_part = [x for x in orbit if (x-r)%23==0]
                x = orbit_part[0]
                generated = {translate(complement(x,j),t) for j in range(11) for t in range(23)}
                assert generated==set(orbit_part) and len(generated)==253
    print('Tubular cycle lengths at 23 cubed: 3, 33, 33, 759, 759; three free 253-point orbits in each large cycle.')


def golay():
    # One binary degree-eleven factor of Phi_23. Reversing all finite indices
    # interchanges it with its reciprocal and preserves all reported orbit sizes.
    generator = sum(1<<j for j in (0,1,5,6,7,9,11))
    reciprocal = sum(1<<j for j in range(12) if generator>>(11-j)&1)
    product = 0
    for j in range(12):
        if reciprocal>>j&1:
            product ^= generator<<j
    assert product==(1<<23)-1
    words = {0}
    for j in range(12):
        words |= {w^(generator<<j) for w in words}
    assert len(words)==4096
    octads = set()
    for w in words:
        ext = w|((w.bit_count()%2)<<23)
        if ext.bit_count()==8:
            octads.add(tuple(j for j in range(24) if ext>>j&1))
    def label(o):
        if 23 in o:
            return 'C'
        center = sum(o)*pow(8,-1,23)%23
        return 'A' if center in o else 'B'
    assert Counter(label(o) for o in octads)=={'C':253, 'A':253, 'B':253}
    for color in 'CAB':
        orbit_part = {o for o in octads if label(o)==color}
        start = min(orbit_part)
        images = {tuple(sorted((a*x+b)%23 if x<23 else 23 for x in start))
                  for a in {pow(13,j,23) for j in range(11)} for b in range(23)}
        assert images==orbit_part
    print('Extended binary code: 4096 words, 759 octads; infinity / centroid-in / centroid-out = 253 / 253 / 253.')


def explicit_dictionaries():
    modulus = 23**3
    generator = sum(1<<j for j in (0,1,5,6,7,9,11))
    generators = (generator, generator^(generator<<1), generator^(generator<<2))
    seeds = [tuple(j for j in range(23) if w>>j&1)+((23,) if w.bit_count()%2 else ())
             for w in generators]

    def step(x):
        return ((x*x-29)*pow(4,-1,modulus))%modulus

    def affine(o,a,b):
        return tuple(sorted((a+b*t)%23 if t<23 else 23 for t in o))

    for sign in (-1,1):
        y = (-7+sign*23)%modulus
        lookup = {}
        for seed in seeds:
            current = y
            for j in range(11):
                for a in range(23):
                    lookup[(current+a*529)%modulus] = affine(seed,a,pow(13,j,23))
                for _ in range(69):
                    current = step(current)
            y = step(y)
        assert len(lookup)==len(set(lookup.values()))==759
        for x,octad in lookup.items():
            assert lookup[(x+529)%modulus]==affine(octad,1,1)
            z = x
            for _ in range(69):
                z = step(z)
            assert lookup[z]==affine(octad,0,13)


def synchronized_offsets():
    for m,want in [(5,3),(23,3),(25,3),(115,9)]:
        h = pow(2,-1,m)
        scale = 6*pow(7,-1,m)%m
        observed = []
        for u in range(m):
            for v in range(m):
                x,y = u,v
                readings = []
                for _ in range(3):
                    readings.append((-1+scale*(x+2*y))%m)
                    x,y = (-x-3*y)*h%m, (x-y)*h%m
                if all((readings[i]**2-29-4*readings[(i+1)%3])%m==0 for i in range(3)):
                    assert (u*u+3*v*v-28)%m==0
                    observed.append((u,v))
        assert len(observed)==want


if __name__=='__main__':
    stripe()
    valuations()
    shell()
    golay()
    explicit_dictionaries()
    synchronized_offsets()
