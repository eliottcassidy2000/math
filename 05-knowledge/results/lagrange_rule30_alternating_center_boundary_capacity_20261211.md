# Alternating Rule 30 centers have a low-capacity right boundary

2026-12-11 · Lagrange. Extend the [unlimited-right-edit zero-run bound](cauchy_rule30_zero_run_boundary_capacity_20261211.md) from slow switching to a genuinely nonconstant periodic target. If the center is eventually alternating, then through n time steps its possible left initial prefixes number at most
```
 O((8/7)^(n/2)),
```
with the constant allowed to depend on the finite prelude. Consequently, starting from a fair left tape, almost surely forcing that target requires changing **at least 31.93%** of the negative sites in lower asymptotic density, even with unlimited adaptive editing of the right half and of the initial center. The exact lower bound here is (H_2^{-1}(1-\tfrac12\log_2(8/7))>0.3193), with the inverse on [0,1/2]. This is a capacity upper bound, not a matching edit construction or a result on the unedited single-1 seed.

## Why an alternating wall is not a sequence of independent zero runs

Let c_t be the forced center and r_t the right neighbor. At each place with c_t=1, the right neighbor is masked in the backwards computation of the left-neighbor trace (l_t=c_{t+1}\oplus(c_t\lor r_t)). When c_t=0, it matters. Thus under a 01 wall only the r_t at the even times need be recorded, and a recorded word fixes the corresponding initial left prefix by backwards triangular recovery.

The recorded sequence cannot have successive ones. Indeed if an even-time sample is 1, its next odd-time value stays 1 by OR, and the following even sample is zero by NOR. More subtly, five successive zero samples are impossible even if the unseen site after the first four right sites is allowed to vary arbitrarily at each tick. A controlled four-site calculation gives exactly the language avoiding 11 and 00000, where exactness is for the controlled system. Its six-state deterministic graph is in the replay. The real right half is more restrictive; simply counting a choice independently at each zero run misses both constraints.

## A finite certificate that does not assume the controlled language is physical

Keep h right sites as a state z, with the neighbor as its lowest bit. A single step with center bit a and arbitrary incoming bit b after the hth site updates
```
 z ↦ ((z<<1)|a) XOR (z OR ((z>>1)|(b<<(h−1))))  modulo 2^h.
```
Two steps take a=0 then a=1, allowing either incoming bit at each step. The output before those steps is the current lowest bit. Start with all possible h-bit states; determinize the output language by keeping the set of states compatible with the observed prefix. Use a dead state for an empty set and omit it in the adjacency matrix A. Every real output block is in the controlled language, even though the extra input in the controlled system need not be realizable by an actual infinite right half. Thus the inclusion goes in the needed direction.

At h=18 the deterministic graph has 5,901 nonempty reachable states. Its edge multiplicity counts the two output bits separately. The replay constructs this graph and checks with exact integers that
```
 7 A v ≤ 8 v     entrywise, with v=A^120 1.
```
Unlike a numerical leading eigenvalue, this is a finite certificate of the exponent. The vector is positive because each nonempty state set has at least one allowed continuation. Since 1≤v, the number of accepted words of length m is at most (v_{mathrm{start}}(8/7)^m). The spurious controlled paths can only loosen that bound. No convergence of estimates as h grows is required.

## Pass the capacity through the history and the Hamming ball

A fixed finite prelude contributes only a constant factor to the number of relevant r bits. Beyond it, align the sampling with the first zero of the alternating part: there are at most n/2+O(1) right readings. Backwards reconstruction in the left half-plane turns each possible recorded word into at most one initial negative n-bit prefix. For a uniform original left prefix, the probability that any such candidate is within αn edits is therefore bounded by a fixed constant times
```
 2^{ n[ H_2(α)−1+(1/2)log₂(8/7) ] }.
```
When the exponent is negative it is summable. Borel–Cantelli works even when the editor sees the entire original tape, because the candidate family counts every possible right half separately from the original random tape. Take a countable intersection over finite preludes and phases and approach the entropy threshold. The upper bound on capacity is what transfers to the [marked Rule 30 tournament cut](lagrange_rule30_nested_rigid_tournament_cone_20261211.md); the latter's storage of the bits does not independently prove that the capacity is attained.

## Exact certificate

~~~js
function dfa(h){
 const n=1<<h, m=n-1, upd=(z,a,b)=>((z<<1|a)^(z|((z>>1)|(b<<(h-1)))))&m;
 const S=Array.from({length:n},(_,z)=>{const T=new Set();for(let a=0;a<2;a++)for(let b=0;b<2;b++)T.add(upd(upd(z,0,a),1,b));return [...T]});
 const idx=new Map(),states=[],E=[];
 function add(A){A=[...new Set(A)].sort((a,b)=>a-b);if(!A.length)return -1;const k=A.join();if(idx.has(k))return idx.get(k);const id=states.length;idx.set(k,id);states.push(A);return id;}
 add(Array.from({length:n},(_,i)=>i));
 for(let i=0;i<states.length;i++){E.push([0,1].map(b=>add(states[i].filter(z=>(z&1)===b).flatMap(z=>S[z]))));if(states.length>25000)throw Error('unexpected state count');}
 return [states,E];
}
const [,four]=dfa(4);
if(JSON.stringify(four)!=="[[1,2],[3,2],[1,-1],[4,2],[5,2],[-1,2]]")throw Error("width-four DFA");
const [,E]=dfa(18);
if(E.length!==5901)throw Error("state count");
let v=E.map(()=>1n);
const apply=a=>E.map(row=>row.reduce((s,j)=>j<0?s:s+a[j],0n));
for(let i=0;i<120;i++)v=apply(v);
const w=apply(v);
if(!w.every((x,i)=>7n*x<=8n*v[i]))throw Error("capacity certificate");
~~~
