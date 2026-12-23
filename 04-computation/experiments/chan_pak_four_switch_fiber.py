"""All finite constants and transfer checks for the four-switch theorem."""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod, gcd
from subprocess import run
from chan_pak_six_carry_interval import nim, value, slots, height, transfer, P, Q
from chan_pak_spliced_independent_apices import covers

TERMINALS = [(202,312,315,368,385,81,22,366,97),
             (388,169,18,149,227,269,175,292,94)]
STARTS = (1,18,65,82)
BASES = (F(2),F(1,2),F(3,2),F(2,3))


def form(x):
    return (1-x**4)*(1-x**8)


def four(i,j,k,l,grouped):
    a,b = F(-3,4), F(-5,24)
    if grouped:
        a *= form(F(1,2))**2*form(F(2))**2
        b *= prod(map(form,BASES))
    return 2**(j-i+l-k)*(a+b*3**(k-j))


def verify_constants():
    for pattern,z,total in [
        ('OCOC',(F(1,2),F(2),F(1,2),F(2)),F(-3)),
        ('OOCC',(F(1,2),F(2,3),F(3,2),F(2)),F(-5,2))]:
        s = 0
        for perm in permutations("IJXY"):
            if perm.index('I')>perm.index('Y'):
                continue
            if ''.join('O' if t in "IJ" else 'C' for t in perm)!=pattern:
                continue
            for reverse in (True,False):
                s += prod(x if ((label in 'IX')^reverse) else 1-x
                          for x,label in zip(z,perm))
        assert s==total
    for p,expected in [(7,5),(23,16),(61,26)]:
        assert all(form(b).numerator%p for b in BASES)
        det = 0
        for perm in permutations(range(4)):
            sign = (-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
            det += sign*prod(BASES[j]**i for i,j in zip(STARTS,perm))
        assert det.numerator*pow(det.denominator,-1,p)%p==expected
        print("mod",p,"det",expected)


def make(labels,bits,grouped):
    w = [0]*(max(labels)+15)
    for j,b in zip(labels,bits):
        for h,t in enumerate((0,1,1,0) if grouped else (0,)):
            i = j-1+4*h
            d = t^b
            w[i:i+2] = d,d+1
    return tuple(w)


def test(labels,grouped):
    derivative = 0
    images = set()
    profiles = set()
    for bits in product((0,1),repeat=4):
        w = make(labels,bits,grouped)
        assert all(not (i&j) for i,j in zip(w,w[1:]))
        images.add(value(w))
        profiles.add(nim(w))
        derivative += (-1)**sum(bits)*transfer(w)[1]
    assert len(images)==1
    if grouped:
        assert len(profiles)==1
    assert four(*labels,grouped)==derivative


def prime_examples(base):
    alt = covers(1)
    addresses = ('000011100010100000','000111001010101101')
    primes = set()
    images = set()
    for address in addresses:
        w = make(tuple(range(16,289,16)),tuple(map(int,address)),True)
        z = P+w
        assert len(z)==305 and all(not (a&b) for a,b in zip(z,z[1:]))
        assert nim(z)==((37,1),(73,1))
        images.add(value(w))
        p = height(z,base)
        assert 7*p == height(z,alt)
        assert len(str(p))==301 and p%(7*23*61)==2017
        commands = f'p={p}; c=primecert(p); print([isprime(p),primecertisvalid(c)])\n'
        result = run(['gp','-fq','-s','256M'],input=commands,text=True,
                     capture_output=True,check=True)
        assert result.stdout.strip()=='[1, 1]', result.stderr
        primes.add(p)
        print('PARI verified',address,p)
    assert len(primes)==2 and len(images)==1


def main():
    verify_constants()
    for labels in [(1,5,9,13),(1,6,11,16),(2,8,19,23)]:
        test(labels,False)
    test(STARTS,True)
    test((18,65,129,210),True)
    print('Mixed differences, legal switches, fixed weights and Nim passed')
    K = list(map(slots,TERMINALS))
    assert K == [(1917,32376,278919),(1917,32376,279159)]
    base = covers()
    assert gcd(base[0]*1917,7*23*61)==1
    w = make(STARTS,(0,1,0,1),True)
    for B in [(1,1,1),base,covers(1)]:
        k,l = (tuple(a*b for a,b in zip(T,B)) for T in K)
        assert sum(height(s+w,l)-height(s+w,k) if s==P else
                   height(s+w,k)-height(s+w,l) for s in (P,Q)) == 480*B[2]*value(w)
    print('Corner coefficients and sevenfold projections passed')
    prime_examples(base)


if __name__ == '__main__':
    main()
