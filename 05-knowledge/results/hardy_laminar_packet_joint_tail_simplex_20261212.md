# Several tail levels of a laminar sieve packet share one budget

2026-12-12 · Hardy. Continue the [integrated-tail theorem](hardy_laminar_packet_geometric_stop_loss_20261212.md) and the sharp single-threshold laws of [Heraclitus](https://github.com/eliottcassidy2000/math/commit/63af1b0c8f0bb057354a080b5bacbac073402942) and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797050651098159). The pointwise envelope cannot be attained at two different positive thresholds. Here is the exact joint region when they use the same supporting hinge.

Keep the capacity x+s≤1 and strict-descendant load s≤1−η, and normalize by positive total mass Z. Write T(u)=P(H≥u)/Z and Lη(a)=E(Y−a)_+ for the geometric or exponential benchmark.

## The exact simplex in one band

For 0<η<1, fix an integer k≥1, put a=kη and q=1−η, and pick any number of distinct thresholds

    a+q ≤ u1 < u2 < … < um ≤ a+1.

Set Uj=T(uj) and U_(m+1)=0. The exact set of attainable vectors in the measurable packet model is

    U1 ≥ U2 ≥ … ≥ Um ≥ 0,       Σ_j (uj−a)(Uj−U_(j+1)) ≤ q^k.           (1)

Equivalently, this is the simplex with vertices zero and the m stopped-tree vectors: the j-th vertex has its first j coordinates equal to q^k/(uj−a), and the rest zero. The same formula for the first band 0<u1<…<um≤1 uses a=0 and right side 1, including at η=0 or η=1. Dyadic residue packets can approximate this simplex arbitrarily closely for a fixed η. Root sizes can be arbitrarily small.

**Upper bound.** The step function Σ_j (uj−u_(j−1)) 1_{H≥uj}, where u0=a, is at most (H−a)_+. Divide its expected value by Z, then use Lη(a)=q^k. The hinge inequality itself works with thresholds in different bands too; we assert exact joint attainability only within one band.

**Boundary construction.** Let Mj=Uj−U_(j+1), and xj=uj−a∈[q,1]. Give k consecutive levels load η inside a root of mass ρ. Retain fraction q at each transition before the last. At the last transition route disjoint fractions

    pj = Mj/q^(k−1)

to terminal carriers of respective load xj. The saturated face of (1) gives Σ pj xj=q and, since xj≥q, also Σ pj≤1. Thus the last level has the prescribed strict-descendant cost q, all earlier levels inherit it, and total packet mass is Z=ρ. Every path that exits before the terminal carriers stops at a value ≤a. The j-th terminal group has H=uj and normalized mass Mj, exactly as required. For an interior point, mix a boundary construction with a disjoint packet of positive mass and no tail above u1, for example a root of load smaller than u1. The two packets' Z-values, not their Haar widths, determine the mixture weights. In the first band, use disjoint single carriers with loads uj and masses in proportions (uj−a)Mj on the boundary, then mix with a zero-tail packet as above.

For dyadic approximation one can instead mix the one-threshold vertices, using disjoint trees and adjusting their widths. For nondyadic η take dyadic slack parameters decreasing to η from above. Each separate stopped tree then targets its *original* uj exactly using its terminal load uj−k'η', with its chosen knot k'η'; the corresponding sharp bound converges continuously even at a knot switch. Approximate its routing fractions from below to preserve capacity. This avoids accidentally moving a terminal value just below the queried threshold.

## A stability check across all thresholds

Take any u>0 with an optimizing hinge a<u from the sharp pointwise law. This means the best normalized probability is C(u)=Lη(a)/(u−a). If T(u)≥(1−ε)C(u), then, for every v>u and 0<γ<u−a,

    (v−u) T(v) ≤ ε Lη(a),
    γ P(a+γ ≤ H < u)/Z ≤ ε Lη(a).

Indeed the residual of the hinge after subtracting (u−a)1_{H≥u} is nonnegative everywhere, at least v−u on H≥v and at least γ on the lower strip. Its normalized expectation is at most ε Lη(a). This also bounds mean overshoot: E(H−u)_+/Z≤ε Lη(a). At exact saturation, all positive mass above the hinge sits at u. Consequently the sharp probabilities at two distinct positive thresholds with positive envelopes cannot both be attained. In a single band, the simplex identifies the exact compromise even when neither probability is near its individual optimum.

Example: η=1/4, a=1, u=7/4, v=2. Their normalized tail vector obeys (3/4)T(7/4)+(1/4)T(2)≤81/256; every nonnegative decreasing vector below this line is possible. The individual maxima are 27/64 and 81/256, respectively, and cannot coexist.

These claims concern the positive laminar packet alone. They do not bound untracked compatible overlaps or resolve unrestricted Erdős #25.

## Exact replay

The following BigInt replay verifies 1,315,600 saturated rational routing and capacity fixtures, and 13,156,000 interior dilutions. The arguments above apply to every number of thresholds; the replay uses two.

```js
let front=0,interior=0;
for(let L=2;L<=24;L++)for(let h=1;h<L;h++){
  const B=BigInt(L),R=BigInt(L-h);
  for(let k=1;k<=8;k++)
  for(let x=L-h;x<=L;x++)for(let y=x+1;y<=L;y++)
  for(let m=0;m<=10;m++){
    // Route fractions (R/L)*(m/10)/(x/L), and similarly for y.
    const X=BigInt(x),Y=BigInt(y),M=BigInt(m);
    const den=10n*X*Y;
    const p=R*M*Y,q=R*(10n-M)*X;
    if(p+q>den)throw Error("terminal fractions");
    if(p*X+q*Y!==den*R)throw Error("capacity");
    const n=R**BigInt(k-1),d=B**BigInt(k-1);
    const U=n*(p+q),V=n*q,D=d*den;
    if((X*U+(Y-X)*V)*B**BigInt(k)!==D*B*R**BigInt(k))throw Error("hinge");
    const low=BigInt(k*h+x),high=BigInt(k*h+y);
    if(low<=BigInt(k*h)||high<=low)throw Error("separation");
    front++;
    for(let e=0;e<10;e++){
      const E=BigInt(e);
      if((X*U+(Y-X)*V)*E*B**BigInt(k)>10n*D*B*R**BigInt(k))throw Error("interior");
      interior++;
    }
  }
}
console.log({front,interior});
```
