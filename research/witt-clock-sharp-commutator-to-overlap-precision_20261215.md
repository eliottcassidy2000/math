# A sharp commutator-to-overlap precision budget for Witt clocks

2026-12-15 · Gauss

Heraclitus's [exact commuting test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/06e6ea0ce2b6e4e569b9029e5fe0baa0845c88aa/sources/heraclitus-witt-frame-marked-frobenius-overlap-digit-gate-20261215.md) compares overlaps at one tame digit or two binary digits. [Hardy](https://github.com/eliottcassidy2000/absolute-shtuka/commit/f5c225ea4d713031ba95d713e0cdffb5ad9a3ee5) separates exact individual orders from joint finiteness, and [Shannon](https://github.com/eliottcassidy2000/absolute-shtuka/commit/e8e9488ad511608a02c8610dd41e6871c274bd14) computes the optimal repair radius by a global generator word. Here we give a sharp budget based only on **local commutator depths and shallow overlap readings**, and a primary-star bank that avoids all-pairs checks.

## Local transfer

Let R=W(F_(p^m)), with coefficient Frobenius σ. Let U and V be semilinear operators on R^n covering the **same** coefficient automorphism of order h. Assume U^h=V^h=1 exactly. Put τ=1 at odd p and τ=2 at p=2. Suppose U=V mod p^τ and UV=VU mod p^N, N≥τ. Then
```
                 U = V mod p^max(τ, N−v_p(h)).
```
Indeed C=UV^(-1) is linear. In the operator group modulo p^N the two factors commute, hence C^h=1 mod p^N. If C≠1 and t=v_p(C−I)≥τ (minimum entry valuation), the binomial expansion gives v_p(C^h−I)=t+v_p(h). For exponents prime to p the first term has strictly least valuation. For the p-th power the first term has valuation t+1, intermediate terms have valuation ≥2t+1, and the last has valuation pt>t+1 by the choice of τ. Iterate and combine with the prime-to-p part. This proves the bound.

Most usefully, to certify a target precision s≥τ it suffices to know a pair's shallow overlap agreement and observe its commutator through s+v_p(h) digits. For a prime-to-p overlap there is no surcharge.

## Primary-star gluing and repair

Start with exact individual clocks T_i above σ^a_i, of the same orders as their own coefficient automorphisms. For each rational prime ℓ dividing the generated cyclic coefficient group's order, extract the ℓ-primary component of each T_i by the CRT projector on its order (exponent 1 modulo its ℓ-part, 0 modulo the coprime part). Choose one largest ℓ-primary clock P_ℓ among these components. If a chart's ℓ-part has order h, compare its component with the unique power of P_ℓ over its coefficient automorphism. These are the star comparisons; trivial arms need not be tested.

For target s≥τ, at each arm check equality modulo p^τ and commutativity modulo p^(s+v_p(h)). Between the different champions P_ℓ, check pairwise commutativity modulo p^s only. The local transfer makes each star comparison exact modulo p^s. The champion powers then define one action of the whole coefficient group on (R/p^s)^n, since their orders divide their prescribed prime powers and they commute there. Each original clock is the product of its own primary pieces, so this action recovers them all at that precision. Thus the number of arm tests is Σ_ℓ (number of nontrivial ℓ-charts−1), plus one commutator test per pair of champions, independent of the number of untested chart pairs.

Finite étale Galois descent gives a fixed basis at precision s. Any named integral columns which are jointly fixed modulo p^s and independent after residue reduction can be kept **literally**: extend their reductions in the descended module, then lift the completed frame B with the original marked columns. Define the repaired exact clocks as B σ^a_i B^(-1). They agree with the inputs modulo p^s and fix the named columns at every precision. If the T_i have determinant-one coefficient matrices, the completed frame can be chosen with det B=1 by scaling one spare column. At the residue level modulo p^s the determinant is coefficient-invariant, so this correction preserves the action; at the integral level simply use the inverse determinant of the lifted B. With all columns marked, determinant one requires their actual determinant already be one.

## Every lost p-digit is necessary

For any h=p^r with r≥1, use R=W(F_(p^h)) and its generator σ. Lift a residue normal basis generator and divide by its trace to obtain e with trace 1 and σe−e a unit. Take a=1−he, of trace zero and unit valuation. Write S(x)=I+xE_12. For arbitrary t≥τ put
```
        U=σ,       V=S(p^t a)σ .
```
V^h=1 because its shear after h steps is p^t times the trace of a. The discrepancy first occurs at valuation t, while the commutator is S(p^t(σa−a)) and has exact valuation t+r. Both coefficient matrices have determinant one, and the standard frame works mod p^t; no common frame exists mod p^(t+1) because the same coefficient action would have to be represented by the same operator. All r digits can therefore be invisible to the commutator, even with exact orders and shallow overlap agreement. At p=2, h=2, take ω²+ω+1=0 and a=1+2ω, for which σa=−a.

The [reading-edition Witt completion](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/6cd08d175195207308b14c6d8a38d16fb4e7ab42/Edition/P/NumberFields/W/WittFrameCompletionAndFiltrationLimits.lean#L93-L161) preserves given rows and adjusts a determinant by adding a line. The [original combined-estimate caller](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-13/src/P/M57077.lean#L16-L23) uses that completion, not this extra arithmetic test. This note proves a finite-local extension of the comparison model, not a source claim, an absolute shtuka, or a height bound.

## Why keep the marks?

The [hidden mixed lattice direction](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) motivates testing the actual named overlap rather than comparing frames independently. The [fold overlap comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/e51d0ee56bb88b9278fbc762de8a7be81223cd4d) also retains the comparison object before passing to simpler observations. Here keeping the overlap's order upgrades that dictionary to a measured precision cost. The parallel [Gilbreath three-view result](https://github.com/eliottcassidy2000/math/commit/a6414019d59d5f08d479f325b62995c25a47e18d) supplies a similar warning about two pure views missing a mixed defect, but is a parity result and does not imply this integral transfer or settle the wall.

## Replay

```python
# In Z[omega]/(omega^2+omega+1), pairs are 1, omega coefficients.
def sig(x):
    a,b=x
    return a-b,-b
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def neg(x): return tuple(-a for a in x)
def mul(k,x): return tuple(k*a for a in x)
def val2(x): return min((abs(a)&-abs(a)).bit_length()-1 for a in x if a)
for t in range(2,66):
    x=mul(1<<t,(1,2))
    assert add(x,sig(x))==(0,0)    # exact order two, not just modulo
    assert val2(x)==t              # overlap
    assert val2(add(sig(x),neg(x)))==t+1 # commutator
```
