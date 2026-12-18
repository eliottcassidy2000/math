# The 144 Pell-frieze rail is forbidden for Collatz sums, but not differences

Take the accelerated positive odd map, 3x+1=2^a y, with x,y positive odd and a>=1. Keep the orientation of the square-sum mark: a sum x+y and a forward drop x-y are different tests.

The archived [four-ray integral frieze](https://github.com/eliottcassidy2000/math/blob/9921570a50ea4315244e923c665d88c0b908686d/research/tournament-four-ray-integral-frieze-pell-price.md) has minimum m=4,144,4900,... and maximum 6,204,6930,... . Write u_j+r_j sqrt(2)=(3+2 sqrt(2))^j for j>=1. Squaring gives its X=1+4r_j^2 and Y=u_j r_j, so its minimum is exactly r_j^2 and u_j^2-2r_j^2=1. In particular 144=12^2 is the second rung, with u=17.

**No-go theorem (all rungs, all outgoing exponents).** Suppose x+y=r^2 and u^2-2r^2=1. Then D=2^a+3 divides 3r^2+1. For a=1 this requires r^2=3 mod 5, impossible. For a>=2, D is 3 mod 4 and therefore has a prime p=3 mod 4 to odd multiplicity. Modulo p we would have 3r^2=-1 and 3u^2=1, hence (3ur)^2=-1, impossible. This veto is purely local, not a height bound or conjecture about cycles.

**Changing only the sign reverses the result.** Every Pell rung gives a genuine downward edge with a=2:
```
x=4r^2+1, y=3r^2+1, x-y=r^2.
```
Both are odd because the specified Pell sequence has even r. More generally, a signed mark S=x+e*y, e in {+1,-1}, has candidate y=(3S+1)/(2^a+3e), x=S-e*y. At e=-1 a=1 is impossible when S>0. For an unscaled square drop, odd a>=3 is impossible: D'=2^a-3 is 2 mod 3, so some odd prime p|D' is 2 mod 3. The congruence 3r^2=-1 implies that (-1+3r)/2 is a nontrivial cube root of unity mod p, a contradiction. It is nontrivial since p is neither 2 nor 3. This odd-exponent veto does not require the Pell equation.

## Exact 144/1440 test and the tenfold twist

For S=144 or 1440 the numerator is respectively 433 or 4321=29*149. The complete integer enumeration (a,x,y) is:
```
144  sum:  none        drop: (2,577,433)
1440 sum:  none        drop: (2,5761,4321), (5,1589,149)
```
Enumerate a>=1 while 0<2^a+3e<=3S+1 and test division and positive odd endpoints. For the negative-sign test start at a=2. In particular the tenfold scale adds a five-halving witness which is impossible for any positive unscaled square drop. Do not identify marks from the numerator or size alone.

On the twisted **sum** rail x+y=10r_j^2, substitute the Pell equation to obtain 15u_j^2=14 mod (2^a+3), rather than 3u_j^2=1. The former Gaussian veto is gone: the following modular-period tests give infinitely many real edges in each indicated phase (positive j).
- a=3, modulus 11: j=1,5,7,11 mod 12. The first edge is 29 -> 11, sum 40.
- a=6, modulus 67: j=16,18,50,52 mod 68.
- Every a=2 mod 3 is vetoed by 7 (would need r_j^2=3 mod 7); every a=1 mod 4 is vetoed by 5.

Exact replay for the two periods:
```python
def phases(a):
    d = 2**a+3
    r,s = 0,2
    out,j = [],0
    while True:
        if (30*r*r+1)%d == 0:
            out.append(j)
        r,s = s,(6*s-r)%d
        j += 1
        if (r,s)==(0,2):
            return j,out
assert phases(3)==(12,[1,5,7,11])
assert phases(6)==(68,[16,18,50,52])
```
The recurrence is invertible and is precisely the Pell recurrence. In either phase the quotient y is positive odd and x=10r_j^2-y is positive odd; substitution proves a is exact. The theorem covers all exponents on the unscaled rail, but the two twisted phase tests do not classify every exponent.

## Archive dictionary

- **144 is a structural identification**, not just an echo: the frieze determinant is the square Pell coordinate used by the veto. The square mark here is the same named edge observable as in [the dyadic crossing lemma](https://github.com/eliottcassidy2000/math/blob/b7dc729e65070949a53ba27540ec134248050890/research/littlewood-collatz-square-marks-unconditional-dyadic-crossings.md).
- **1440=10*144 is the twist and also the size of a different archived return ambiguity**: the [Chan–Pak next-interface record](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/chanpak_next_interface_bits_20261115/README.md) shows an exact 1440 separation after low slots agree. The reusable distinction is to keep the next named return, not to identify the two invariants. Here the extra information is the signed edge observable and the exact power of two: the 1440 drop has two lifts, the 144 drop one. No tournament-count identity or Collatz convergence follows.
