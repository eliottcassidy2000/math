# Pay for prime-grid first exits by the whole speed profile, not the fastest runner

Write n for the number of moving speeds relative to one stationary observer and set ρ=1/(n+1). The [earlier one-collision grid repair](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/05-knowledge/results/lrc_prime_grid_missing_slot_20261128/README.md) gave a sufficient test involving the maximum speed. This note gives an exact no-wrap test with a cheap sufficient count. It handles **any number of collision speeds**, and accommodates very large noncollision speeds when sufficiently many others are small. This is an unconditional construction whenever its stated smaller block witness is supplied, not the general conjecture.

## Mark the colliding block, then count the other runners’ forbidden multipliers

Choose a prime p≤n+1 and split the positive integer speeds into C, those divisible by p, and S, those not. Let C be nonempty. Choose δ≥0 with ||cδ||≥ρ for every c∈C (for example, if C={Δ} take δ=ρ/Δ). At t=a/p+δ with a a nonzero residue, C is already safe independently of a.

For s∈S, let r be the least positive residue of as mod p. Since p≤n+1, the starting position r/p is in [ρ,1−ρ]. Its lift stays in that very same safe arc throughout the forward shift iff
```
r ≤ p(1−ρ−sδ).
```
Equivalently the forbidden multipliers for s are exactly
```
F_s = { −j s⁻¹ mod p : 1 ≤ j ≤ b_s },
b_s = min(p−1,max(0, ceil[p(ρ+sδ)]−1)).
```
The strict comparison matters at equality: if j=p(ρ+sδ), that time is still allowed. The unit grid supplies a no-wrap witness for the chosen δ **if and only if** the union of these explicitly marked sets does not fill all p−1 multipliers. In particular Σ b_s < p−1 suffices, without assuming distinct residues of S. Replacing the sum by the union also retains useful overlap when the inequality narrowly fails. Allowing wrapped arcs would be a different, larger test.

The proof is just monotonicity of the lift from a safe starting slot to the forward endpoint and invertibility of s mod p. The [marked overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests preserving the named multiplier while combining the exclusions. The two-stage choice resembles the [Gilbreath guard bank](https://github.com/eliottcassidy2000/math/blob/261dac661ee9a3a5cd08be34647419645515f91a/research/gilbreath-cap144-41-guard-explicit-bank.md): resolve the common block once and price distinct residual slots after that. No probabilistic assumption on multipliers is needed.

## An unbounded family beyond the archived maximum-speed condition

For any prime p≥5 and integer k≥p−2 take p moving speeds
```
1,2,…,p−2,   Δ=pk,   S_big=(p−2)pk + p−1.
```
The noncollision residues fill all nonzero slots. At δ=1/((p+1)Δ), each of the p−2 small speeds has b_s=0 since s≤k=Δ/p. For the large speed, b_s≤p−2: indeed p(1+S_big/Δ)/(p+1)≤p−1, using S_big/Δ≤p−1−1/p from k≥p−2. Therefore it cannot block all multipliers. More explicitly S_big≡−1 mod p, so a=p−1 puts it at r=1; take t=(p−1)/p+δ. The collision speed is exactly at the threshold 1/(p+1) and all other speeds stay safe. This family is primitive (speed 1 is present) and its largest speed is approximately (p−2)Δ, far beyond the earlier sufficient max-speed cutoff S_big≤(p+2)Δ/p. At p=13, k=11 the moving speeds are 1,…,11,143,1585 with witness t=1849/2002.

There is also a simple multiblock family without any separate smaller-runner theorem. Take q collision speeds p,2p,…,qp with q≤n and δ=1/((q+1)p). All of them have distance at least 1/(q+1)≥ρ. Apply the same forbidden-multiplier test to the remaining speeds. For fixed relative phase on C, division by the common grid prime never charges the same collision speed again.

## Replay

```js
for(const p of [5,7,13,17,29])for(const k of [p-2,p-1,50]){
 const D=p*k, N=(p-2)*D+p-1;
 const vv=[...Array(p-2)].map((_,i)=>i+1).concat([D,N]);
 const Q=(p+1)*D, T=(p-1)*(Q/p)+1;
 for(const v of vv){const r=(v*T)%Q;if((p+1)*Math.min(r,Q-r)<Q)throw Error([p,k,v]);}
}
```

Recent computer-assisted advances include [Allikvere’s 14- and 15-runner preprint](https://arxiv.org/abs/2609.02604v2). The point of this family is a uniform first-exit mechanism, not a new finite runner-count record. The obstacle to a general proof here is that no prime and safe collision-block offset have yet been shown to leave an uncovered multiplier for every speed set.
