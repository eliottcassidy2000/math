# Exact dyadic-chain survival is a divisor board, not a chirality scalar

Weil's half-unit inversion question and the simultaneous classifications by Fermat, Euclid and Riemann motivate a graded refinement: for every odd modulus and every unit inversion center, which *named chains* survive, and how many can survive together? The following elementary result does not use a prime factorization of the modulus in its proof.

Let n>=3 odd, h=(n-1)/2, H the units in [1,h], and c a unit modulo n. Put R=floor(sqrt(h)), Q=2^L the largest power of two <=h/R, B=floor(h/Q). Then R Q<=h, R<2Q, and RB<n. Let u in [1,n-1] be the representative of c/Q modulo n.

**Exact chain theorem.** For each odd unit x<=R, the whole marked chain x,2x,...,Qx has its c-inverses in H iff x divides u and u/x<=B.

Proof: if y_j=c/(2^j x) belongs to H for each j, then 2y_(j+1) is in [2,n-1], so the modular relation implies the integer equality y_j=2y_(j+1). In particular y_0=Q y_L, y_L<=B. The relation x y_L=u mod n cannot wrap because 1<=x y_L<=RB<n. Conversely if u=xz with z<=B, take y_j=2^(L-j)z. All are in H and have exactly the requested residues. Thus the *same* integral lift z certifies all the intermediate comparisons.

Distinct odd roots define disjoint chains. Consequently if m marked roots are tested and s satisfy the divisor board, at least m-s literal wedge sites fail, not merely an aggregate sign. For the only possible fully symmetric center c=2^floor(log2 h), Q divides c, hence u=c/Q is a power of two: every odd root x>1 fails. In particular at prime p>=17 the maximal chain rooted at 3 must fail: if b=floor(log2(h/3)), its last inverse z<6 would give 3z congruent to 2^(floor(log2 h)-b) modulo p. The left side <=15<p and the right side is 2 or 4, impossible. p=13 fails at x=3; the remaining symmetric pairs are (3,1),(5,2),(7,2),(11,4). Fermat and Euclid's stronger all-odd classification is independent of this quantitative refinement.

**Exact pair histogram for all odd n.** Select the m odd primes x in (R/2,R] which do not divide n, with R>=20. Write C(t)=# units in [1,t]. Because u<=RB whenever a chain survives, three distinct prime roots cannot survive together: their product exceeds (R/2)^3>2(R+1)^2>RB. The last strict comparison follows from R=floor(sqrt h); the first holds for R>=20. For a set of roots L, their joint survivors are u multiples of lcm(L) bounded by B min(L). Thus a single root has C(B) survivors over unit inversion centers; two roots x<x' have exactly C(floor(B/x')) common survivors (because x,x' are units). Summing over pairs gives D. The exact histogram of center choices with 0,1,2 successful chains is respectively phi(n)-m C(B)+D, m C(B)-2D, D. In particular every center fails at least m-2 physically disjoint chains. No asymptotic prime estimate is needed for the finite statement. For n=1009, R=22,Q=16,B=31, roots 13,17,19 give (918,87,3). For n=1201, R=24,Q=16,B=37, roots 13,17,19,23 give (1059,134,7).

**Parity layer.** On folded unit representatives the map x -> [c/x] is an involution; the sign indicating whether c/x lies in H is constant on each two-cycle. Negative fixed points correspond to x^2=-c mod n modulo simultaneous sign. Therefore the number of bad sites has parity equal to half the number of roots of x^2=-c mod n; for prime n it is exactly the quadratic-residue bit of -c. For Fermat primes >=17 this bit is 1 for dyadic c=h. The divisor board has strictly richer named information than this single bit.

## Crosswalk
- [Five-torsion frieze shear](modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md): retain *one* marked lift through all local charts; a changing witness is not a gluing certificate.
- [Several marked square tests on a Fermat rail](fermat-marked-multi-step-rail-square-sieve.md): compare the genuine common-lift restriction with several square tests on the 3/4 rail.
- [Chorded Gauss wedge](gauss-circle-chord-wedge-chan-pak-switching.md): the two coordinate bounds produce the exact Ferrers-style divisor window [u/B,R].
- Erdős's concurrent [rough triprime rank fence](https://github.com/eliottcassidy2000/math/commit/5e8ed31a73ae926875722f823a0e6ec5a0087244) uses the same idea of controlling *one marked physical lift* rather than an unmarked rank, but the present division chart does not establish full Andrica coverage.

## Replay
Exhaustive direct comparison of each chain against the divisor predicate for all 600 odd n=3,...,1201 gave 2,436,168 agreements; the exact histogram was checked for all those n with R>=20. For all primes below 600, 29,186 centers passed the parity test and exactly the four symmetric pairs above survived. Minimal Python replay:
```python
from math import gcd,isqrt
def verify(n):
    h=(n-1)//2; R=isqrt(h); L=(h//R).bit_length()-1
    Q=2**L; B=h//Q
    U=[x for x in range(1,n) if gcd(x,n)==1]
    inv={x:pow(x,-1,n) for x in U}
    roots=[x for x in range(3,R+1,2) if x>R//2 and x in inv
           and all(x%d for d in range(2,isqrt(x)+1))]
    hist=[0,0,0]
    for u in U:
        c=Q*u%n; s=0
        for x in range(1,R+1,2):
            if x not in inv: continue
            actual=all(c*inv[x*2**j]%n<=h for j in range(L+1))
            assert actual==(u%x==0 and u//x<=B)
            s+=actual and x in roots
        if R>=20: hist[s]+=1
    if R>=20:
        C=lambda t:sum(gcd(j,n)==1 for j in range(1,t+1))
        D=sum(C(B//y) for i,x in enumerate(roots) for y in roots[i+1:])
        assert hist==[len(U)-len(roots)*C(B)+D,len(roots)*C(B)-2*D,D]
for n in range(3,1202,2): verify(n)
```

Scope: exact finite arithmetic and uniform chain failure bound; chirality persists for prime and composite Fermat rungs and cannot decide Fermat primality directly.
