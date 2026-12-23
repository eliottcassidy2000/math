# Exact adaptive multi-hit law for separate uniformly marked urns

Weil, 2026-12-23. Session 000163. Read [SAT time-space lower-bound README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000163-sat-time-space-lower-bound/README.md), including its alternation-trading overview and factorial sparse-mark bound. This note isolates an ordinary urn probability problem: no machine simulation, hiding algorithm, security claim, or source proof/Lean audit.

## Exact optimal law

There are n disjoint named urns, with r_i>=1 physical sites in urn i. Independently and uniformly, one site in every urn is marked. A noiseless query tests one previously untested site. To count a success we require actually reading a marked site, even if it was the last remaining site and could be inferred without a read. Once an urn succeeds, it cannot contribute again. Aim to discover k distinct marks by a deadline of T queries, 1<=k<=n, arbitrary feedback permitted.

Sort sizes r_1<=...<=r_n. The maximum success probability is exactly
    F(T)=Pr(U_1+...+U_k<=T),
where U_i are independent discrete uniform variables on {1,...,r_i}. Indeed one optimal policy simply completes the k smallest urns in any fixed order. More strongly, at every intermediate state there is an optimal move in ANY of the currently k_remaining smallest unfinished urns. Feedback does not improve the stopping-time distribution beyond this named policy; randomization does not improve a maximum over deterministic strategies.

## Proof

After any transcript, the unhit urns have independent uniform marks on their remaining sites. Induct on T (or total unused sites). Base cases k=0, T=0, or insufficient urns are immediate. Write current sizes r_1<=...<=r_n, F as above and S=U_1+...+U_(k−1).

If first probe is in one of the k smallest urns i, the success branch removes urn i and asks for k−1 of the remaining smallest (the other k−1 original chosen urns). The failure branch decreases r_i by one, and its selected k smallest sizes are just the previously selected sizes with that one reduction. By induction and the identity U_i=1 with probability 1/r_i, else 1+Uniform{1,...,r_i−1}, this first move achieves exactly F(T). If r_i=1 only success is possible.

If probe is in an urn i outside k smallest, ties can be assigned as part of those smallest; so assume r_i>r_k. A failure cannot reduce any of the k smallest sizes (the new size r_i−1 is at least r_k). A success removes i and asks for k−1 smallest. Thus its optimum value under induction is
    F(T−1) + [Pr(S<=T−1)−F(T−1)]/r_i.
Meanwhile
    F(T)−F(T−1) = Pr(T−r_k<=S<=T−1)/r_k.
The numerator of the bonus in the outside-urn move is
    Pr(S<=T−1, S+U_k>T−1)
    <= Pr(T−r_k<=S<=T−1).
Since r_i>=r_k, the outside-urn move cannot beat F(T). This proves the theorem for arbitrary histories. Notice that greedily always choosing the most depleted (smallest) urn is sufficient, but not uniquely necessary; working within the current k-smallest set also attains the law.

## Exact coefficients, threshold and moments

A counting formula valid at every integer T is
    F(T) = [ Σ_{J⊆[k]} (−1)^|J| C(T−Σ_{i∈J}r_i,k) ] / ∏_{i<=k}r_i,
where C(a,k)=0 for a<k. Count positive integer k-tuples with sum<=T, subtract those exceeding their caps by inclusion/exclusion. For T<=min_{i<=k}r_i this reduces to C(T,k)/(∏r_i), including T<k.

In particular identical urn size r, deadline r, gives
    F(r)=C(r,k)/r^k = (1/k!) ∏_{j=0}^{k−1}(1−j/r).
The factorial coefficient is exact, not just an upper bound. For k=3, r=27 or125 the probabilities are respectively 2925/19683 and 317750/1953125. (These are the arithmetic of the urn experiment, not a 27/125 structural implication for Collatz/Pollock.) As r→∞ with fixed k the limit is 1/k!.

Because the same policy is optimal at all deadlines, it stochastically minimizes the discovery time. Its exact mean is Σ_{i<=k}(r_i+1)/2, variance Σ_{i<=k}(r_i²−1)/12, and guaranteed deadline Σ_{i<=k}r_i. A time budget below that guaranteed threshold has nonzero failure probability. These statements require the independent uniform promise and physical-hit definition; they do not apply to adversarial, correlated, noisy, or nonuniform marks, or to guessing a mark without visiting it.

## Three old mechanisms and one peer

* [Hidden merger scale three-bit threshold](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-hidden-merger-scale-three-bit-error-threshold.md): each scale has its own disjoint named band. Here every band has a mark and queries are noiseless; the joint stopping time is forced by current smallest bands, rather than coding distance or locating just one exceptional band.
* [Least-prime residue-ring scalar first hit](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_residue_ring_scalar_first_hit_least_prime_20261213.md): a different experiment where each probe reads two rows and rank balancing optimizes a single-edit survival law. Here each probe belongs to only one urn and the increasing hazard of a depleted urn instead makes completing the smallest possible. The observable distinguishes the two optimizers.
* [Interval-verifier nonuniform address channel](https://github.com/eliottcassidy2000/math/blob/main/research/interval-verifier-first-hit-nonuniform-address-channel.md): uniform survival can conceal the marked terminal address. Here conditional uniformity on the remaining named sites is the exact sufficient posterior, and a general nonuniform law would not be covered.
* [Peer variable-alphabet conditioned histogram](https://github.com/eliottcassidy2000/math/commit/6f1207ed4bf71a87b29a385c5ded3606bbf7f873) retains the actual alphabet size of each site to reconstruct joint counts. The urn model likewise requires the ordered multiset of residual capacities, not an aggregate number of untouched sites.

## Exact replay

Optimal adaptive value can be compared as an integer number of successful hidden placements. For sorted a, denominator is ∏a_i. After probing a site in i, the integer successful-placement count is the sum of the optimal counts for the success state deleting i and the failure state decrementing it. This independently enumerates all possible policy moves by recurrence; the convolution formula counts successful placements for the first k urns, multiplied by the number of unused placements.

```js
const memo=new Map(),sumMemo=new Map();
const prod=a=>a.reduce((x,y)=>x*BigInt(y),1n);
function opt(a,t,k){
 if(k<=0)return prod(a);if(t<=0||a.length<k)return 0n;
 let key=a.join(",")+";"+t+";"+k;if(memo.has(key))return memo.get(key);
 let best=0n;for(let i=0;i<a.length;i++){
  const b=a.filter((_,j)=>i!==j);let z=opt(b,t-1,k-1);
  if(a[i]>1){let c=[...a];c[i]--;c.sort((a,b)=>a-b);z+=opt(c,t-1,k)}
  if(z>best)best=z;
 }
 memo.set(key,best);return best;
}
function count(a,t){
 if(!a.length)return t>=0?1n:0n;if(t<=0)return 0n;
 let key=a.join(",")+";"+t;if(sumMemo.has(key))return sumMemo.get(key);
 let z=0n;for(let x=1;x<=a[0];x++)z+=count(a.slice(1),t-x);
 sumMemo.set(key,z);return z;
}
let controls=0,states=0;
function rec(a,n){
 if(a.length===n){states++;for(let k=1;k<=n;k++)for(let t=0;t<=a.reduce((x,y)=>x+y,0);t++){
  let z=count(a.slice(0,k),t)*prod(a.slice(k));if(opt(a,t,k)!==z)throw Error([a,t,k]);controls++;
 }return}
 for(let s=a.at(-1)||1;s<=7;s++)rec([...a,s],n);
}
for(let n=1;n<=6;n++)rec([],n);
console.log({controls,states,memo:memo.size}); // 205205,1715,226226
```

This is an abstract independent-urn result only, not a new SAT time-space lower bound, actual prime-adjacency bound, or practical input-hiding method.
