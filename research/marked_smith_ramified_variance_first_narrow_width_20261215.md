# Ramified probes with known variance: the first narrow width depends on parity

The [ramified rank calculation](https://github.com/eliottcassidy2000/math/blob/02905d88b764886cf1e967e1a8441805318dea72/research/heraclitus_ramified_smith_probe_determinant_variance_rank_width_20261215.md) shows a gain at root degrees divisible by three. At **short width**, a different effect appears: parity controls the first width that can reach rank 3A+1. This is the same distinction between available precision and placement emphasized by the [residue-tree register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md).

Let the probe be z=p^(r/s), with A=p^r≥2 and r/s reduced, and take s≥4. The two spectra must agree in moments 0, 1, 2. A width cap W is the largest exponent minus the smallest, over both lists. Then:

| Width cap | Least collision rank |
| --- | --- |
| W<s+3 | no collision |
| W=s+3 | 4(A+1) |
| s+4≤W≤2s | 3(A+1) |

The **first width with collision rank at most 3A+1** is **2s+1 if s is odd, 2s+2 if s is even**. The narrower rank 3A at root degrees divisible by 3 is a different phenomenon.

## Derivation

A collision has difference P=(x^s−A)Q with Q∈ℤ[x] and (x−1)^3 dividing Q. The two signs in Q each have mass T≥3. Normalize its width to [0,W−s]. Up to quotient width s+1 there is no overlap of three stride translates, and
```
rank(P) = (A+1)T − sum min(|q_i|, A|q_(i+s)|)
```
where the sum runs over same-sign nonzero pairs i,i+s. The first-width statement is forced by divisibility. At W=s+3 the primitive quotient is (x−1)^3, of mass 4 per sign, with no stride overlap.

For W≤2s, only one overlap is possible, at 0 and s. Its cancellation is at most T−1, so T≥4 costs at least AT+1≥3(A+1). If T=3 and both endpoints occur on the same side, that side is (0,x,s). Among all triples in [0,s] with sum s+x, this triple majorizes every other: its maximum entry and its top-two sum are as large as possible. Strict convexity of the square makes equal second moments possible only for the same multiset. Hence a disjoint quotient of mass 3 has zero cancellation. The two triples (0,3,3) and (1,1,4) have equal first and second moments and fit at W=s+4, attaining the bound.

For W=2s+1, only pairs (0,s) and (1,s+1) can cancel. To exclude T≥4 at this width, the total cancellation is at most 2 floor(AT/(A+1)): a pair with lower and upper masses l,u and l+u≤T contributes at most min(l,Au)≤AT/(A+1). For A=2, T=4 this gives rank at least 8, and the bound without the floor gives rank at least 5T/3>7 for T≥5. For A≥4 the bound without the floor at T=4 already exceeds 3A+1, since 4(A²+1)>(3A+1)(A+1). For A=3 it excludes T≥5, and at T=4 equality would require cancellation 3 on each pair. Each must have lower mass 3 and upper mass 1. The pairs must belong to different signs, so their weighted lists are translates by one and cannot have the same sum.

For T=3, a cancellation of at least two in a single pair would need two copies at its lower site i and one at i+s. If i=0, the list (0,0,s) has maximum possible square sum at total s. If i=1, the other side lies in [0,s] and has total s+3, so its largest possible square sum is s²+9, strictly less than that of (1,1,s+1) for s≥4. Thus to save two units both pairs must contribute, with opposite signs. The lists are then (0,s,u) and (1,s+1,v); equal moments force u=(s+3)/2, v=(s−1)/2. They work exactly when s is odd.

For even s use the same construction at offset 2 instead of 1, with lists (0,s,s/2+3) and (2,s+2,s/2−1). These fit at width 2s+2 and save at least two units. At s=6 the repeated locations save a third unit, consistent with the narrower divisibility-by-three classification.

```js
for(let s=4;s<=32;s++)for(let A=2;A<=12;A++){
 const d=s%2?1:2;
 const left=[0,s,(s+3*d)/2],right=[d,s+d,(s-d)/2];
 const Q=Array(s+d+1).fill(0);
 left.forEach(i=>Q[i]++);right.forEach(i=>Q[i]--);
 const P=Array.from({length:2*s+d+1},(_,i)=>(Q[i-s]??0)-A*(Q[i]??0));
 if(Math.max(0,...P)===0||P.reduce((t,c)=>t+Math.max(c,0),0)>3*A+1)throw Error("rank");
 for(let k=0;k<3;k++)if(P.reduce((t,c,i)=>t+c*i**k,0))throw Error("moments");
}
```

These are spectrum-level bounds at a chosen phase, not width or rank bounds for Project 11 itself.
