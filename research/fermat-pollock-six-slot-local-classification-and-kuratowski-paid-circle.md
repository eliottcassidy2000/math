# Fixed-moment Pollock: sharp six-slot local law, 42 phases, and the convex graph drawing control

18 December 2026 · Fermat. Exact residue theorem; independent integral drawing construction with crossing pairs. Neither is a proof of the five-/seven-summand global conjectures or an independent verification of Kintali's full planar proof.

## 1. Sharp local threshold with the two lower moments fixed

Write F(x)=(x³−x)/6. For n centered indices x_i let S=e1=sum x_i, E=e2=sum_(i<j) x_i x_j, Q=sum x_i²=S²−2E. Newton gives

    J=sum F(x_i)=(S³−S)/6 − SE/2 + e3/2.

**Theorem.** For six slots, fix any integers S,E. Every p-adic target J in Z_p can be realized with exactly these first two elementary moments, simultaneously in the sense of the same moment prescription at every prime, if and only if

    S=3 mod 6,    E=2 mod 6,    E≠S² mod 7.

The local obstruction is entirely at 2,3,7. Thus precisely 42 pairs (S,E) mod 42 pass the full local test: seven choices of S, seven of E, exclude one E per S. Equivalently S odd and divisible by 3, Q=5 mod 12 and Q≠−S² mod 7. For each finite modulus the p-adic solutions combine by CRT, and positive distinct index representatives may be chosen by adding separate multiples of 6M without altering the congruences. This does not assert one integral tuple with exactly the prescribed moments or a height bound. Indeed fixing exact moments gives only finitely many integral tuples.

**Five slots cannot fill even four consecutive totals with those moments fixed.** Enumerate residue x mod 16, which determines F(x) mod 8 and S,Q mod 8. An exact cyclic bitset DP reaches all moment states. At n=5 its 32 attainable (S,Q) fibers have 24 masks with 4 values and eight with 6 values; no mask has four consecutive cyclic residues. The maximal run is 3, and this is sharp over actual positive distinct indices: all three rows below have S=140,Q=5872:

    2,11,27,47,53 -> 45597
    4,8,28,48,52  -> 45598
    3,9,29,45,54 -> 45599

For n≤3 the max cyclic run is 1; for n=4 it is 2 (modular bound). Thus even the strongest possible five-slot angular bank cannot cover four adjacent totals without changing lower moments. The new six threshold is distinct from [Weil's near-cubic cardinality threshold](https://github.com/eliottcassidy2000/math/blob/5c940ef3dcb4f52cdf803f9d5ff4915980e4ffdc/research/weil-pollock-six-slot-cubic-capacity-and-prime-tape-loss.md) and [Euler's nine-slot universal prescribed-moment theorem](https://github.com/eliottcassidy2000/math/blob/c745625520711f9e035c888fd90fe5c07bda5156/research/pollock-nine-slots-universal-dyadic-three-moment-lift.md): our lower moments are selected to be uniformly good, not arbitrary.

### Small primes: necessity and lifting

For 2 the six-slot mod-8 bitset has full masks exactly for S odd, Q=1 mod4, equivalently E even. Translate indices by a common integer to move S mod8 to 3; this preserves E parity since E changes by 5hS+15h²=h(odd+h) mod2. For each E even mod8 and all e3 even mod8 the enumeration of six residues mod8 supplies a tuple with three distinct mod4 values, as checked below. The Jacobian of (e1,e2,e3) in those three variables is a signed Vandermonde product; its 2-adic determinant valuation is exactly 1. Hensel's multivariable criterion (residual divisible by 2³, determinant valuation 1) lifts every desired exact (S,E,e3); e3=2J−(S³−S)/3+SE is even when S odd,E even. Thus the exact p-adic fiber is universal.

For 3 the complete six-slot e1,e2,e3 mod9 census shows exactly the nine (S,E) pairs with S=0,E=2 mod3 have full e3 masks mod9. In these classes at mod3 the triples of residue counts are (4,1,1),(1,4,1),(1,1,4), giving e3=0,1,2 respectively, all with distinct residue classes. The Jacobian is a unit, and the target e3 expression is integral since S³−S divisible by 3. Thus Hensel gives every lift.

For p=5,7,11,13,17,19,23, exact enumeration of sorted six-tuples (615,399 combined tuples incl mod8 and3) shows every (S,E) covers all e3 with unit Vandermonde except precisely the seven (S,S²) at p=7, which miss two e3 each. These are failures even without nonsingularity. The replay below asserts the stronger complete census of each prime. This is not a claim about all e3 choices with distinct *mod p* indices; only three distinct residues are needed for the Jacobian.

### Large primes: three paired centers produce an elliptic-curve certificate

For p≥29 set mean m=S/6 and center offsets (A,B,C)=d(1,2,−3), d nonzero. Use six indices m+A±u,m+B±v,m+C±w. Write Q'=Q−S²/6 and let V be the desired centered cubed sum. Then fixing the two higher sums gives
    U+V_2+W=(Q'−2(A²+B²+C²))/2,
    A U+B V_2+C W=(V−6ABC)/6,
where U=u²,V_2=v²,W=w². Their affine-line solution has three nonconstant coordinate functions. Two of those functions have a common zero only at one of three exceptional V:
    6ABC+3 A_i Q'−6 A_i(A²+B²+C²).
As polynomials in d these have cubic coefficients −120,−204,216, nonzero for p≥29, so at most nine bad nonzero d for any target V. Choose a remaining d. The three affine linear forms L_i(t) have distinct roots.

Expand product_i(1+chi(L_i(t))): each single character sum is zero, each double is of absolute value one, and the triple is bounded by 2sqrt(p), by Hasse's theorem on the nonsingular genus-one curve y²=product_i L_i ([original source](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/)). Removing the three zeros costs at most twelve from the unnormalized sum. The number of t with all three nonzero squares is therefore >= (p−15−2sqrt(p))/8 > 0. Choose square roots. Each of the three pairs has two distinct points; if the six indices used only two residues, all three centers would have to coincide. So at least three residues are distinct and the elementary-moment Jacobian has a unit minor. Hensel lifts every prescribed triple over Z_p. This proves the all-prime classification.

The three paired centers are selected in response to the target, not locked across targets. This is precisely the lesson of the [two-reflection-center barrier](https://github.com/eliottcassidy2000/math/blob/84c5b4544d401832798d568b17c608adc6c45d01/research/pollock-two-reflection-centres-cannot-fill-cubic-interval.md).

## 2. K5, K3,3, Petersen and a concrete boundary on cyclic paid drawings

Kintali's new [Every Planar Graph has an Integral Drawing](https://hexagonmath.org/2612.03660v1) claims the Harborth/Kleber results via recursively chosen paid triangular and pentagonal cells. His [strategy, PDF pp. 2 and 4](https://hexagonmath.org/pdf/2612.03660v1#page=4) selects the pentagonal rim *during* construction, then uses two arc/receiver extension tasks and fills intermediate cyclic cells with rational-length chords. The relevant contribution is replacing a fixed pentagon's simultaneous five-distance insertion demand by compatible moving boundaries. I have read those strategy sections, not independently checked all lemmas of the claimed proof.

A useful exact control is possible without that theorem. For every prescribed convex cyclic order on every finite graph, one can give all vertices integral coordinates with every pair distance integral, achieving exactly the crossing-pair count of that order. For rational increasing t_i in [0,1/2), set
    z_i = (1−t_i²+2 i t_i)/(1+t_i²),    P_i=z_i²  (complex notation).
All vertices lie on one circle in increasing argument. The chord length |P_i−P_j|=2|Im(z_i conjugate(z_j))| is rational. Clear all denominators by one common dilation. Every two disjoint edges cross exactly when their endpoints alternate along the cyclic order. There is no three-collinear degeneracy. Count *pairs* of crossing edges (not necessarily distinct intersection points).

For complete K5 every order has five crossing pairs. For K3,3 the alternating order gives exactly three; exhaustive 60 rotation/reflection-normalized orders yield crossing histogram {3:6,5:36,9:18}. For Petersen, label outer pentagon 0..4, inner star 5..9 with edge i~i+2, matching spokes. Exhaustive 181,440 normalized orders give minimum **9** crossing pairs, attained by 120 orders; one is (0,1,2,3,4,7,9,6,8,5). The proof is this finite enumeration, not a claim that Petersen's unconstrained crossing number is nine. The usual unconstrained crossing numbers are different; K5 and K3,3 obstruct planarity and Petersen contains their relevant minor/subdivision. In particular no mere cyclic arithmetic completion can deliver crossing-free drawings of these graphs. It also cannot replace Kintali's general planar argument because planar graphs need not admit an outerplanar order.

With t_i=i/(2n), one explicit common integral radius is lcm_i((2n)²+i²)^2; for n=5,6,10 the construction checked all 10,15,45 pair distances respectively by exact integer square equality. A dense family of paid cyclic orders does *not* allow arbitrary plane positions. That is the literal geometric analogue of the local fixed-moment theorem: residue-wise free charts do not guarantee a prescribed real-height tuple.

In the index assignment geometry, the incidence columns of a connected graph generate the integral sum-zero lattice (use a spanning tree). K5 and K3,3 therefore give the same kind of first-moment transfer after slot count is accounted for, not the same planarity. The next moment consumes another mark, and the three-variable Vandermonde is the local certificate of surviving freedom. Petersen's disjoint-pair edges on five slots mark two independent reflections, while our six-slot proof requires *three* centers. Distinguish graph minor, movable directions, and actual integral points.

## 3. Reproducible local and crossing checks

```python
from itertools import combinations_with_replacement, permutations, combinations
def F(x): return (x*x*x-x)//6
def elementary(a,m):
    s=e=h=0
    for x in a:
        h=(h+e*x)%m; e=(e+s*x)%m; s=(s+x)%m
    return s,e,h
def moment_masks(n,m,regular=None):
    z={}
    for a in combinations_with_replacement(range(m),n):
        if regular and len({x%regular for x in a})<3: continue
        s,e,h=elementary(a,m)
        z[s,e]=z.get((s,e),0)|(1<<h)
    return z
# five/six-slot S,Q,J bitset
z={(0,0):1}
for n in range(1,7):
    w={}
    for (s,q),mask in z.items():
        for x in range(16):
            k=((s+x)%8,(q+x*x)%8); d=F(x)%8
            w[k]=w.get(k,0)|(((mask<<d)|(mask>>(8-d)))&255)
    run=max(max(sum(1 for l in range(1,9) if all(mask>>((i+j)%8)&1 for j in range(l)))
                for i in range(8)) for mask in w.values())
    assert run==[1,1,1,2,3,8][n-1]
    if n==5: assert sorted(v.bit_count() for v in w.values())==[4]*24+[6]*8
    if n==6: assert {k for k,v in w.items() if v==255}=={(s,q) for s in [1,3,5,7] for q in [1,5]}
    z=w
z=moment_masks(6,8,4)
assert all(z.get((3,e),0)&85==85 for e in (0,2,4,6))
z=moment_masks(6,9)
assert {k for k,v in z.items() if v==511}=={(s,e) for s in (0,3,6) for e in (2,5,8)}
assert moment_masks(6,3,3)[0,2]==7
for p in [5,7,11,13,17,19,23]:
    z=moment_masks(6,p); r=moment_masks(6,p,p); full=(1<<p)-1
    good={(s,e) for s in range(p) for e in range(p) if p!=7 or e!=s*s%p}
    assert {k for k,v in z.items() if v==full}==good=={k for k,v in r.items() if v==full}
for a,t in zip([(2,11,27,47,53),(4,8,28,48,52),(3,9,29,45,54)],range(45597,45600)):
    assert sum(a)==140 and sum(x*x for x in a)==5872 and sum(map(F,a))==t
def cross_census(n,edges):
    pairs=[(e,f) for e,f in combinations(edges,2) if len(set(e+f))==4]
    lo=10**9; count=0
    for rest in permutations(range(1,n)):
        if rest[0]>rest[-1]: continue
        p={v:i for i,v in enumerate((0,)+rest)}
        k=0
        for (a,b),(c,d) in pairs:
            l,h=sorted((p[a],p[b]))
            k+=((l<p[c]<h)!=(l<p[d]<h))
        if k<lo: lo=k; count=0
        if k==lo: count+=1
    return lo,count
K5=list(combinations(range(5),2)); K33=[(i,j) for i in range(3) for j in range(3,6)]
P=[e for i in range(5) for e in ((i,(i+1)%5),(i+5,5+(i+2)%5),(i,i+5))]
assert [cross_census(5,K5),cross_census(6,K33),cross_census(10,P)]==[(5,12),(3,6),(9,120)]
```

## 4. Archive connections and scope

- [Oct. 18 finite unit-circle graphs](https://github.com/eliottcassidy2000/math/commit/b75f4939293794c04521a88a0dd4b620621f034a): Clebsch G4's distance-two layer is Petersen, and no K5/K3,3 subgraph occurs in that specific unit-distance graph. Adjustable integer paid lengths are a different constraint from one universal unit length.
- [Oct. 28 Gaussian/Eisenstein modular-map attractor](https://github.com/eliottcassidy2000/math/commit/4e324540738c34b98da4cb8cdfda88e27bd847ce): K5, K3,3 toroidal maps and the hemi-dodecahedral Petersen. Embedding surface, not just adjacency, is the marker.
- [Sep. 25 Collatz Kuratowski/Tait lane](https://github.com/eliottcassidy2000/math/commit/f5f9f8e410bf6a4b8ff7b56c9957c926847d27dc): the Althöfer union graph's reported K3,3/K5/Petersen thresholds 52/68/104 are model-specific, not Collatz descent. Graph realization and arithmetic orbit landing remain different.
- [March tournament chain-complex Euler analysis](https://github.com/eliottcassidy2000/math/commit/835d5b915f76016e667c8b97f4c696ba0670198a) has 42 in a chain dimension, not our CRT phase count. [Prouhet integer-book collisions](https://github.com/eliottcassidy2000/math/commit/b326b29cec21a6a97ca85d311cd5b0c58dc959ac) keep the exact lower moments before varying a readout.

The local six-slot law identifies the only three bad prime types of prescribed moment fibers; the actual short-height integral lift remains the essential missing absolute-shtuka/Pollock step.
