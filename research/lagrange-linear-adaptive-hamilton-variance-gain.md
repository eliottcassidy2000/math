# A constant-factor adaptive gain at linear Hamilton observation budgets

The [four-read exact gain](https://github.com/eliottcassidy2000/each-problem/commit/173e7169b0b111f6a0de1741fa064432646dc960) asks whether any growing linear bank has a nonvanishing proportional advantage. The [triangle-to-star policy](https://github.com/eliottcassidy2000/each-problem/commit/f9756e4f9be871a76e6d6141d7986bd03de755ac) already gives an additive linear gain in scaled variance for budgets below n. This note gives a constant advantage when n<k<2n.

Let P=H/EH for a uniform labeled tournament, c_n=2/[n(n−1)], and k/n→x∈(1,2). Divide explained variance by c_n² n². The fixed-bank optimum tends to

    L_fixed(x) = (1+(x−1)²)/2.

A two-stage adaptive bank attains the limit

    L_adapt(x) = L_fixed(x) + 2(x−1)(2−x)/π.

At k≈3n/2 the improvement is 1/(2π) above 5/8, or a factor 1+4/(5π). This proves a strict gain over every fixed bank at that same linear budget, not an optimal adaptive curve.

## Reduction to observed signed wedges

The quadratic Fourier read is −c_n times Q, the sum over vertices of products of signs of pairs of outward arcs at that vertex, including inward arcs as negative signs. For any predictable selection rule the unqueried signs remain independent fair signs conditional on the transcript: the selected sequence is determined by the observed signs, so a transcript specifies a subcube. The conditional Q keeps exactly the wedges in the revealed graph.

If an entire transcript is measurable in a deterministic O(n)-edge set E, the higher-order Fourier remainder contributes conditional variance O(n^(-4)). Indeed a nonzero degree-d coefficient has absolute value at most 2^(d/2)/(n)_d by the [even-path forest formula](https://github.com/eliottcassidy2000/each-problem/commit/173e7169b0b111f6a0de1741fa064432646dc960). Since (n)_d≥(n/e)^d (geometric mean of the largest d integers is at least the mean over all n, and n!≥(n/e)^n), summing over subsets of E of sizes d≥4 bounds the projected variance by Σ_(d≥4)(C/n)^d/d! = O(n^(-4)). Passing to the smaller transcript cannot increase it. Thus the remainder changes the leading O(n^(-2)) explained variance by o(n^(-2)), including the cross term.

For a fixed bank, the exact quadratic energy is the wedge count Σ binom(deg(v),2). For k/n→x in (1,2), take the vertices of degree >εn. There are O(1/ε) of them, their degree sum is at most k+O(ε^(-2)), and each degree is at most n. Their normalized square sum is therefore bounded asymptotically by 1+(x−1)² by filling one unit capacity before the next. The low-degree normalized square sum is at most 2εx+o(1). Send ε down to zero. A full star and a partial star at a second hub give the matching limit (their shared edge may be assigned to just one hub).

## The adaptive bank

Use two hubs, never query their shared edge, and put d=k−(n−2), which is in [0,n−2] for large n. First query d spokes at each hub. Their signed outscores S₁,S₂ are independent length-d fair walks. Complete the star at whichever hub has the larger absolute outscore, spending a=n−2−d extra edges and making exactly k total queries. The whole transcript uses only the two predetermined stars.

For the hub-centered quadratic Q, the exact variance is

    binom(n−2,2) + binom(d,2) + (a/2) E abs(S₁²−S₂²).

The initial contributions are two times binom(d,2). At each subsequent hub read the new wedge increment is the new sign times the hub's previous partial score. Its conditional square adds the initial selected score squared plus the number of additional steps already taken, because fresh signs are independent. The selected initial square has mean d+(1/2)E|S₁²−S₂²|, proving the formula. Wedges centered at other vertices cause a martingale increment of magnitude at most one when their second incident edge is read, so their aggregate has variance O(n). Its covariance with the hub contribution is O(n^(3/2)), negligible at scale n².

The normalized walks converge to independent standard normals Z₁,Z₂, and their fourth moments are uniformly bounded, so E|S₁²−S₂²|/d→E|Z₁²−Z₂²|=4/π. The last equality factors the difference as 2UV for independent rotated standard normals. Substitution gives the asserted gain. All steps concern observations of labeled uniform orientations; no deterministic reconstruction or quadratic-budget advantage is asserted.

Replay: exact binomial sums at x=3/2 converge to 1/(2π) for the normalized gain.

```js
(() => {
const rows=[];
for(const n of [20,40,80,160,320,640]){
 const k=Math.floor(1.5*n), d=k-(n-2), rounds=n-2-d;
 let B=[1n];for(let i=1;i<=d;i++){const P=Array(i+1).fill(0n);for(let j=0;j<B.length;j++){P[j]+=B[j];P[j+1]+=B[j];}B=P;}
 let numerator=0n;for(let i=0;i<B.length;i++)for(let j=0;j<B.length;j++)numerator+=B[i]*B[j]*BigInt(Math.abs((2*i-d)**2-(2*j-d)**2));
 const den=1n<<BigInt(2*d),base=((n-2)*(n-3)+d*(d-1))/2;
 const gain=Number(numerator)/Number(den)*rounds/2;
 rows.push([n,base/n**2,gain/n**2]);
}
return rows;
})()
```
