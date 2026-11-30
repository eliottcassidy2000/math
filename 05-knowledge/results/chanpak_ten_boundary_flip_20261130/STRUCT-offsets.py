"""Solve the offset equations over all integral shifts, for STRUCT-two profiles."""
from fractions import Fraction
from math import isqrt
import sys

def power_index(r, base):
    if r <= 0:
        return None
    if r < 1:
        power = power_index(1/r,base)
        return None if power is None else -power
    if r.denominator != 1:
        return None
    value, power = r.numerator, 0
    while value % base == 0:
        value //= base
        power += 1
    return power if value == 1 else None

def rational_roots(a,b,c):
    if a == 0:
        return [Fraction(-c,b)] if b else []
    discriminant = b*b-4*a*c
    if discriminant < 0 or isqrt(discriminant)**2 != discriminant:
        return []
    root = isqrt(discriminant)
    return set(Fraction(-b+shift,2*a) for shift in (root,-root))

def offsets(profile):
    constant, left, right, c31, c13, c41, mixed, c14 = profile
    if any((c31,c13,c41,c14)) or mixed <= 0:
        raise ValueError("expected a positive bilinear profile")
    if abs(constant) != 1:
        return []
    # mixed*z = 2*(left*z+right)^2. This polynomial cannot vanish identically.
    roots = rational_roots(2*left**2,4*left*right-mixed,2*right**2)
    hits = []
    for root in roots:
        difference = power_index(root,2)
        if difference is None:
            continue
        exponent = power_index(-(left*root+right),2)
        if exponent is not None:
            v = -1-exponent
            hits.append((v+difference,v))
    return hits

def isolated(profile):
    constant,left,right,c31,c13,c41,mixed,c14 = profile
    if any((c31,c13,c41,c14)) or mixed <= 0:
        raise ValueError("the two ordinary guards imply a positive bilinear mixed term")
    perfect = (1 << 60) * ((1 << 61)-1)
    hits = []
    for sign in (-1,1):
        rest = perfect+sign-constant
        # The smaller width h divides rest in the sense 2^h | rest.
        v2 = (rest & -rest).bit_length()-1 if rest else 121
        for swap in (False,True):
            a,b = (right,left) if swap else (left,right)
            for h in range(2,min(121,v2)+1):
                x = 1 << h
                slope = mixed*x+b
                if slope <= 0:
                    raise ValueError("nonpositive width slope at two or more vertices")
                y,rem = divmod(rest-a*x,slope)
                if rem == 0 and y >= x and y & (y-1) == 0:
                    k = y.bit_length()-1
                    hit = (sign,k,h) if swap else (sign,h,k)
                    if hit not in hits:
                        hits.append(hit)
    return hits

def main():
    # Algebraic positive control; no tournament realization is presumed.
    formal = (1,-1,0,0,0,0,2,0)
    if offsets(formal) != [(-1,-1)] or (1,60,60) not in isolated(formal):
        raise ValueError("failed the exact Euclid–Euler profile control")
    profiles = {}
    for line in sys.stdin:
        *profile,multiplicity = map(int,line.split())
        key = tuple(profile)
        profiles[key] = profiles.get(key,0)+multiplicity
    finite = {-1:0,1:0}
    print("distinct profiles",len(profiles),"unit constant",sum(abs(p[0])==1 for p in profiles))
    counts = {-1: 0, 1: 0}
    for profile,multiplicity in profiles.items():
        for sign,i,j in isolated(profile):
            print("isolated hit",profile,sign,i,j,multiplicity)
            finite[sign] += multiplicity
        hits = offsets(profile)
        if hits:
            print("profile",profile,"offsets",hits,"marked",multiplicity)
            counts[profile[0]] += multiplicity
    print("isolated E61 hits (lower, upper)",finite[-1],finite[1])
    print("marked profile hits (lower, upper)",counts[-1],counts[1])

if __name__ == "__main__":
    main()
