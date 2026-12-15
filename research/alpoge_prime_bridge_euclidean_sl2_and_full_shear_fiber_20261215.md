# Project 11's prime-selection bridge: an exact Euclidean SL₂ frame

This fills in a local step behind the reading edition's [pointwise transfer interface](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ff8c60f8ecdc617f21a4988338937c4d66c74d57/RationalAbc/UniformTransfer.lean#L41-L66), using the [original project-11 transfer](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M00169.lean#L23-L49) from the [MIT release](https://math.mit.edu/~drew/alpoge-anon-claude/). This is a source trace and a local algebraic deduction, not a replacement Lean proof or a completion of the preliminary estimate.

## Translate the coordinates before reading the induction

Fix one factor with positive integer value U. In [M44798:28–44,54–85](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44798.lean#L54-L85) let t be w005506, ℓ=floor(log_q U) be w770292, and E the weighted degree of the factor. Set K=q^(t+ℓ+1), and take the ordinary Euclidean division K=UQ+R with 0≤R<U. After dividing the numerators from w797591 by the powers in w706992, the four slots and common homogenizer are
```
slots:       A = U/q^ℓ,   B = q^(ℓ−tE),   C = R/q^(ℓ+1),   D = Q/q^(t+1)
homogenizer: T = q^(−t)
```
The two appended relations in w290052 are `homogenized factor = A B` and `C T + D A = 1`. The first comes from evaluating the factor at the original point after weighted homogeneous scaling. The second is precisely Euclidean division, or
```
G(U) = [[A, −C], [T, D]] ∈ SL₂(Z[1/q]).
```
This reads the actual extra slots rather than imposing an SL₂ model on them. [M21381:266–293](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M21381.lean#L266-L293) checks both the rational relations and the raw numerator at the marked factor position. This is not a Frobenius transition.

## The reduced first column can forget the entire second column

Work modulo an odd prime power m=p^n at p≠q. Since T stays invertible, all determinant-one frames with the same first column (A,T) form a torsor for the right shears `[[1,λ],[0,1]]`. The lower right slot D alone determines the shear: changing it by λT requires changing −C by λA. If p also avoids U, the −C slot alone is equally good. This is an exact count of m completions for the abstract residue frame. The next observation shows all m actually occur in the displayed integer coordinate rule, even with the other marked scalar B fixed.

Take q=2. Write h=ceil(log₂ m), choose t=h+2, ℓ=t+h+3, and fix any unit residue a modulo m and any E. Let U run through odd integers in [2^ℓ,2^(ℓ+1)) congruent to a mod m. Throughout this progression T is constant, A is constant mod m and B is constant even before reduction. The quotient Q=floor(K/U), with K=2^(t+ℓ+1), sweeps all integers from 2^t to 2^(t+1)−1. Indeed successive U have step 2m, so the decrement of K/U is at most `2^(t+2−ℓ)m≤1/2`. The first admissible U is within 2m of the lower endpoint and the last within 2m of the upper endpoint. Comparing those real quotient values to the endpoint values loses at most 1/2 in each case; flooring gives exactly the claimed starting and ending quotients. The block of quotients has length 2^t≥m; as 2^(t+1) is a unit modulo m, D visits every residue. Thus the entire shear fiber is attained on one marked reduced input. This asserts sharpness for the *local coordinate rule with the allowed parameters free*, not a counterexample to the theorem with all its arithmetic and height hypotheses.

Small witness with q=2, m=9, t=1, ℓ=5: take U=35 and U=53. They are odd units modulo 9 and have the same reduced A; K=128 gives (Q,R)=(3,23) and (2,22). The reduced frames are `[[7,4],[5,3]]` and `[[7,5],[5,5]]`, related by shear λ=4. Holding B fixed does not distinguish them. A direct replay checked every unit class for m=3,5,9,25,27,49,81,121 (256 cases).

## Where the main Lean proof actually returns

- [M20350:17–23](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M20350.lean#L17-L23) constructs one compatible integer lift by coordinatewise Bézout; it does not require the same representative at varying p.
- [M20350:27–52](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M20350.lean#L27-L52) inducts on the vanishing stage. Split an element of the successor sum into an old part killed by induction and a new part. [M39741:60–73](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39741.lean#L60-L73) puts the weighted homogenization of the new part into the enlarged vanishing space.
- [M69435:158–218](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M69435.lean#L158-L218) transports vanishing back at the **same p**: the homogenizer has nonzero first Witt coefficient; a Teichmüller normalization makes it 1 in degree zero. The original-coordinate congruence is lifted to the truncated Witt identity `X_i = z_i T^(w_i)` on the normalized coordinates. Substitution then cancels the weight factors and recovers vanishing at z. In particular this final evaluation step does not reconstruct the auxiliary quotient from the reduced first column; the auxiliary slots were supplied in the enlarged point earlier.

## Compare to the archive without identifying the models

The [nested determinant staircase](https://github.com/eliottcassidy2000/math/blob/5defa16948840b780503ca506d09ccbaadfae826/research/determinant_divisibility_chain_height_ferrers_20261215.md) separates determinant registers from a compatible matrix lift. This fragment exposes the complementary phenomenon: determinant is already exactly 1, yet a full unipotent coordinate can be hidden. The [Collatz affine return counterexample](https://github.com/eliottcassidy2000/math/blob/e5d6b1f68f3a9c086efa517031fb47d299b063e4/research/collatz_route_bank_exact_transport_vs_readout_20261215.md) told us where to look: the missing integer quantity is the quotient, not another reduced sample of the first column.

The next check for the comparison reconstruction is whether any proposed operation that moves the factor frame between primes transports this quotient lane or just its determinant or first column. Neither the local SL₂ identity nor the same-p Witt normalization provides such a cross-prime operation.

```js
for (const m of [3,5,9,25,27,49,81,121]) {
  const h = Math.ceil(Math.log2(m)), t = h+2, l = t+h+3;
  const base = 2**l, K = 2**(t+l+1);
  for (let a=0;a<m;a++) {
    let x=a,y=m; while(y) [x,y]=[y,x%y]; if(x!==1) continue;
    let U=base+((a-base)%m+m)%m; if(U%2===0) U+=m;
    const Q = new Set();
    for(; U<2*base; U+=2*m) Q.add(Math.floor(K/U)%m);
    if(Q.size!==m) throw Error("incomplete fiber");
  }
}
```
