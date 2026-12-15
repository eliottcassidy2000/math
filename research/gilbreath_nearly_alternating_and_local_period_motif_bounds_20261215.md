# Long nonconstant sign motifs force a subquadratic Gilbreath packet

Work in the same strict mixed q-periodic, flat nonzero first half-gap residue model as the [phase-ray relaxation](https://github.com/eliottcassidy2000/math/blob/3a9e2fbb9bc0345ad8b28a6bc397bf6c65243035/research/ramanujan_gilbreath_sharp_integer_ray_relaxation_and_alternating_local_saturation.md), q odd prime. A fixed one-sided local alternating stencil can indeed fit the relaxed width bound. Here a **long actual alternating arc within the q-cycle** forces zeros by a different mechanism: the two parity classes cannot both lose their reciprocal term.

More generally, suppose a cyclic arc of L signs is a prefix of repetitions of a nonconstant sign motif of length 2≤d<q. Put m=min(q,L+2), l=floor(m/d). If l≥1, the input prime packet has length less than
```
                         12 q^(5/2)/l + 2q .
```
In particular, with R equal-sign adjacencies around the q-cycle (breaks in alternation), the input bound is O(R q^(3/2)). With just **one break in alternation** the bound is O(q^(3/2)), although there are roughly q/2 minority signs. This complements the [scattered-minority theorem](https://github.com/eliottcassidy2000/math/blob/70e0e6ccefa02d83f19f371b96477949da9539ef), which can be vacuous for nearly alternating words. The outer q-period, the local motif, and the flat nonzero residue are separate hypotheses.

## A motif with no fully degenerate set of phases

Discard at most q−1 input terms to start on the chosen phase arc; if there are fewer input terms, the bound is already true. Normalize r_j so Δ²r_j=σ_j in F_q and r_(j+kq)=D_j+C(j−j_*)k, C≠0. The j_* phase is exceptional. If J is the number of completely nonzero initial blocks, the marked graph of zero times has no points in blocks 0,…,J−1.

Let μ be the mean of the d signs in F_q. Since d is invertible, the difference map Δ on mean-zero d-periodic vectors is an automorphism: constants are the full kernel before restriction, and the mean-zero space intersects them trivially. Thus Δ²ψ=σ−μ has a d-periodic solution. On the first m phases, the integrated recurrence is
```
             D_j = x' + v' j + μ j(j−1)/2 + ψ_(j mod d).
```
Because the motif is not constant, ψ is not constant. After shifting to w=j−j_*, the phase class r mod d has
```
             D_j = (μ/2)w² + βw + γ_r
```
with common β and constants γ_r differing by the differences of the ψ entries. In particular at least one γ_r≠0. Choose that class; among the m consecutive phases it has at least l indices. Their class index is consecutive, with w=w₀+d u, and their marked zero-block graph is the restriction of
```
           k = −[ (μ/2)w + β + γ_r/w ]/C,    w≠0.
```
The fact that this class has a nonzero reciprocal term is essential. A purely linear class need not meet the block window.

For completeness, on the complete graph with u∈F_q minus the pole, every nonzero Fourier coefficient in (u,k) is bounded by 2sqrt(q): for nonzero k-frequency change variable to w and apply the [Kloosterman bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/), and for zero k-frequency the nonzero u-sum excluding one point has absolute value 1. The zero coefficient is q−1. Put triangular autocorrelation weights of peaks M≥l/2 and N≥J/2 inside the two empty coordinate intervals, as in the [smoothed-rectangle argument](https://github.com/eliottcassidy2000/math/blob/70e0e6ccefa02d83f19f371b96477949da9539ef). Their Fourier L1 norms are qM and qN. Their total on the graph is zero, hence
```
     (q−1) M² N²/q² ≤ 2sqrt(q) M N,
     l J ≤ 8 q^(5/2)/(q−1) ≤ 12 q^(3/2).
```
The bound also holds if J=0. An input prefix stops before q(J+1); restoring the discarded prefix proves the stated packet bound.

In the alternating case, ψ_j=σ₀(−1)^j/4. The two γ values differ by σ₀/2, so even if one vanishes the other gives a full reciprocal readout. Cutting the cycle at its R repeated-sign adjacencies partitions all q sign positions into R alternating arcs with a longest arc L≥ceil(q/R). Since R≥1 (q is odd), this gives the O(R q^(3/2)) bound; the large-R cases can also use the uniform q² ceiling. Likewise, if a sign word decomposes into at most R arcs each following some nonconstant motif of period at most d₀<q, taking the longest arc gives O(R d₀ q^(3/2)) whenever it is nontrivial compared with q². The statement does not claim that a finite local stencil forces a long alternating arc.

## Exact one-break residue calibration

Rotate the single break to the boundary, so σ_j=(−1)^j for j=0,…,q−1. Then C=1, B_q=−1/2 and j_*=1/2 in F_q. For seed (x,v)=(r₀,r₁−r₀),
```
 D_j=x+v j+(j−(j mod 2))/2,       A_j=j−1/2.
```
Varying v can be eliminated by shifting whole blocks: the map on initial data advances v by 1, changes x as specified by the recurrence, and takes a clean cyclic arc to a clean cyclic arc. Thus exhaust x at v=0. Every nonexceptional phase contributes one marked zero time qK_j+j modulo q²; the exceptional phase contributes all its times or none. The longest cyclic zero-gap minus one is exact across seeds and rotations.

At q=3,5,7,11,13,17,19,23 the exact input-residue ceilings are 7,18,25,55,83,66,123,90. At q=509,1009,2003 they are 5667,11644,21835. At q=23 this is **90 input residues**, contrasting with 221 for the one-minority-sign template and 328 across all mixed templates. For q=2003 the one-break maximum occurs at x=295, v=0, between zero times 1011370 and 1033206. These are residue ceilings, not consecutive-prime witnesses.

```js
function alt(q){
 const mod=x=>(x%q+q)%q, inv=[0,1];
 for(let j=2;j<q;j++)inv[j]=mod(-Math.floor(q/j)*inv[q%j]);
 let best=0;
 for(let x=0;x<q;x++){
  const Z=[];
  for(let j=0;j<q;j++){
   const d=mod(x+inv[2]*(j-(j&1))),a=mod(j-inv[2]);
   if(a)Z.push(q*mod(-d*inv[a])+j);
   else if(!d)for(let k=0;k<q;k++)Z.push(k*q+j);
  }
  Z.sort((a,b)=>a-b);
  for(let i=0;i<Z.length;i++)best=Math.max(best,(Z[i+1]??Z[0]+q*q)-Z[i]-1);
 }
 return best;
}
for(const [q,want] of [[3,7],[5,18],[7,25],[11,55],[13,83],[17,66],[19,123],[23,90],[509,5667],[1009,11644],[2003,21835]]){
 if(alt(q)!==want)throw Error(q);
}
```

The exact values through q=23 were also checked by simulating both initial residues over a doubled q² cycle. The motif calculation uses the same principle as the [ordered phase-window atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-phase-window-quadratic-fiber.md): preserve a named phase before reducing, here because its residue class determines which reciprocal term remains. No implication from near alternation to the unconstrained signs of the prime sequence is used.
