# One mod-11 pin rules out joint terminal edits on a finite Gilbreath chart

**Proved reduction; finite-exact prime scope.** Let `p₀=2, p₁=3, …, p_N` be the consecutive prime prefix with 4 ≤ N ≤ 20,000. A candidate integer tape with first two labels 2,3 and the same full comparison signs (including ties) is the original tape if its label at index 4 is 11. Equivalently, it suffices that this one label be prime and zero modulo 11. No primality or consecutiveness test on any of the other candidate labels is needed. This addresses coordinated edits, not just a changed last prime. It does not give the signs of an unobserved prime prefix or prove Gilbreath.

## The three early comparisons

Use right-minus-left signs throughout, and write (x_j) for the candidates. In the prefix through 5 the second difference has positive raw comparison, giving `x₂ − 4 > 0`. The two adjacent prime gaps through 7 tie, giving `x₃ − x₂ = x₂ − 3`, so `x₃ = 2x₂ − 3`. In the prefix through 11, the gap ending at 11 strictly exceeds the gap ending at 7. With (x_4=11) this reads `17 − 3x₂ > 0`. Hence `4 < x₂ < 17/3`, forcing (x_2=5) over the integers and (x_3=7). Note the integrality: the early real interval is not a point. Mod 11 alone is not an equality if the candidate label is allowed to be composite.

## Unit pivots in endpoint order

For right edge (n), define (z_0=x_n), and `z[r+1] = |z[r] − A[r]|`, where (A_r) is the right-edge value in row (r) of the prefix ending at (n-1). Induct in increasing (n). When all previous labels match, the drivers (A_r) are fixed. Through the strict comparisons before the first designated tie, (z_r) is affine in (x_n) with coefficient (+1) or (-1). The tie is therefore a unit-coefficient equation for (x_n). It admits exactly the original value. This is also a *sparse* sufficient sign certificate: for each endpoint (nge5), only its own strict right-edge signs before the first tie and the tie itself are required, in addition to the three early comparisons. No signs deeper on that edge need to be supplied. Conversely, an endpoint with no tie need not be identified even when every earlier label is fixed.

The direct replay finds no tie at endpoints 5 and 11 only (zero-based indices 2 and 4) among indices 2 through 20,000. The last prime is 224743 and the maximum first-tie depth is 61, attained first at 202183. The first-tie depths sum to 141227; after subtracting the depth-2 tie for 7 and then adding the three early comparisons, the sparse certificate for (N=20000) uses 141228 signs out of 200010000. The comparison count includes zeros. This is a finite observation about consecutive primes, not a uniform bound on depth or existence of terminal ties. Even a theorem guaranteeing all these ties would still require a way to control the actual wall.

## Loss ledger and archive links

- This extends the [single-endpoint pivot](https://github.com/eliottcassidy2000/math/blob/25d1c86d18d15d0dce09e6fa5d17336c09db68e2/research/gilbreath_actual_terminal_prime_first_tie_pins_full_signs_20261215.md) and [positive radius rule](https://github.com/eliottcassidy2000/math/blob/d228fb180727e70cce985ed14d72633f85e7f2c7/research/ramanujan_gilbreath_last_prime_full_sign_rigidity_20261215.md): exact zero relations impose unit pivots in a common ordered packet, and the remaining early labels are fixed by an integer interval rather than more rank.
- A mod-11 wheel can genuinely repair a loss that neither full signs nor any single fixed finite residue bank repairs by itself on general integer tapes. For example, the prefix `(2,3,5,7,11)` can end at (11+M) instead for any positive (M). All strict signs and ties agree and every cell is unchanged modulo (M); the last diagonal above the initial label is `(4+M,2+M,2+M,1+M)` instead of `(4,2,2,1)`. If (11) divides (M), the new label is composite. The [wheel through 7 alias](https://github.com/eliottcassidy2000/math/blob/ea673986aa16dcdb55ff5e93707632e8b3edf0b0/research/gilbreath_full_sign_alias_through_seven_sharp_walk_cap.md) uses a different construction, but its 11 seam has this same ownership check. Unlike the [ternary strip](https://github.com/eliottcassidy2000/math/blob/beb34bad8f7f9da7b7c9683439295cfde4c55099/research/gilbreath_prime_two_ternary_strip_exact_three_columns_20261215.md), the result does not assume prior wall values.
- The older [forest/sign-sidecar note](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/05-knowledge/results/forest_20260926_gilbreath.md) distinguishes comparison data from metric labels. Here a chronological address and one certified integer coordinate suffice instead of supplying all metric gaps, because first ties triangulate this particular board. The [signed MC3 joint ray](https://github.com/eliottcassidy2000/math/blob/b40daee0e2d7f2c2fdcfaabfb1ab3151e8e665b4/research/witt-one-unwatched-ray-succinct-joint-height-algorithm.md) illustrates why separate affordable values do not certify a joint packet. The shared mechanism is an ordered elimination with marked observations; the fold equations are equality pivots, not Witt congruences or Project 11 field pivots.

## Replay

Run this as JavaScript. Int32 cells are exact: nonnegative initial labels are below 330001, and absolute differences cannot increase that bound.

~~~js
const N = 20000, S = 330000, bad = new Uint8Array(S + 1), p=[];
for (let i=2; i<=S; ++i) if (!bad[i]) {
  p.push(i);
  if (i*i <= S) for (let j=i*i; j<=S; j+=i) bad[j]=1;
}
const old=new Int32Array(N+1), misses=[];
let max=0, sum=0, worst=0;
for (let n=0; n<=N; ++n) {
  let x=p[n], prev=old[0], tie=0;
  old[0]=x;
  for (let r=1; r<=n; ++r) {
    const save=old[r];
    x=Math.abs(x-prev);
    old[r]=x;
    prev=save;
    if (x===0 && tie===0) tie=r;
  }
  if (n>=2 && !tie) misses.push([n,p[n]]);
  if (tie>max) { max=tie; worst=p[n]; }
  sum+=tie;
}
console.log(JSON.stringify({last:p[N],misses,max,worst,sum}));
~~~
