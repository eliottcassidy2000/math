# Erdős #25: finite prefix deletion exposes the full escaping mass

[Erdős's marked-multiplicity theorem](https://github.com/eliottcassidy2000/math/commit/07a804dc2a4f85aee75205ccc3e7e3a1d9fcb7de) exposes a hidden large witness by random thinning. A **deterministic finite operation** suffices, and it recovers arbitrarily close to the entire escaping mass, simultaneously on all residue charts. This also links the marked count to [Hadamard's boundary measure](https://github.com/eliottcassidy2000/math/commit/f918db2b05a5d85ddfacab1e490e42313c3cceaa).

Use any subsequence admitting a joint harmonic limit ν of the profinite coordinate z of the sampled integer, its binary witness vector B, and its total active count V in the one-point compactification of the nonnegative integers. Put W=sum_i B_i and W_j=sum_{i≤j}B_i, with an infinite sum allowed for W. As usual V≥W almost surely. The joint marginal (z,B) is Haar together with the corresponding cylinder indicators: every finite collection is periodic after the last of its own activations. Let A_j be the activated union **after deleting rules 1 through j**, and Ω_j its unactivated Haar union. For each fixed residue chart P, the limit of the harmonic hit mass of A_j∩P along the same subsequence exists, and its excess over μ(Ω_j∩P) is
```
η_j(P) := ν(z∈P, V>W, W=W_j).
```
In particular the measures η_j are nondecreasing in j, and converge in total variation to the measure η_escape(P)=ν(z∈P,V>W). If an escaping event has mass δ>0, some *finite* prefix deletion exposes at least δ−ε of it at the very same cutoffs, for any ε>0.

## Proof

At each integer, the actual union after deleting the first j rules is exactly the event that total active count exceeds the number of active witnesses among those j. This is a clopen test of the marked state, so the subsequential hit mass is ν(z∈P,V>W_j). The Haar comparison is ν(z∈P,W>W_j). Since V≥W≥W_j, the difference is the displayed event. At any point with V>W there are finitely many visible witnesses, so all are included in some finite prefix. The excess events are therefore nested and exhaust the escaping event. As measures on z, the difference from the limit is nonnegative; its mass tends to zero, giving the total-variation conclusion. The exact argument also applies to natural empirical limits.

The [canonical repeat/startup split](https://github.com/eliottcassidy2000/math/commit/ff5654f0c8dfbb98e7b8fe1a3732f83857c8aaaa) identifies η_j with the corresponding subsequential startup measure of the tail board. The original board only sees η_0, which can vanish even though the increasing tail measures do not. For a synthetic two-state illustration, an atom with visible witnesses exactly {2} and V=2 contributes no excess before deleting rule 2, then contributes its full mass. This illustrates the algebraic detection, not an arithmetic construction of such an atom.

## Consequence for the open question

Use the [published statement](https://www.erdosproblems.com/25) for the original clocks. A positive escaping event for any board produces a board obtained by deleting a *fixed finite prefix* with a positive Haar excess. By the already proved [common-shift Baire amplification](https://github.com/eliottcassidy2000/math/blob/db9559f80627998d27f08c4dc13f561fa4b0321c/05-knowledge/results/erdos25_uniform_harmonic_shift_and_baire_dichotomy_erdos_20261211.md), one fixed profinite shift of that tail would then have no logarithmic density. Thus deterministic tail tests, not a random infinite thinning, suffice for the universal equivalence. Conversely absence of escape gives Haar equality already without deletion. No actual escaping board and no universal bound on escape are proved here.

## Exact marked-state replay

```js
let checks=0;
for(let length=1;length<=10;length++)
 for(let mask=0;mask<2**length;mask++){
  let B=Array.from({length},(_,i)=>mask>>i&1),W=B.reduce((u,v)=>u+v,0);
  for(let V of [W,W+1,W+2,Infinity]){
   let Wj=0,es=[];
   for(let j=0;j<=length;j++){
    if(j)Wj+=B[j-1];
    let e=Number(V>Wj)-Number(W>Wj);
    if(e!==Number(V>W&&W===Wj))throw Error([B,W,V,j]);
    es.push(e);checks++;
   }
   if(es.at(-1)!==Number(V>W)||es.some((x,i)=>i&&x<es[i-1]))throw Error(es);
  }
 }
console.log({checks});
```
