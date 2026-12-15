# Count possible Gilbreath collar meetings by weighted intervals

**Proved for a fixed ordered driver list and an explicitly supplied input inventory.** Upgrade [the two-collar meeting law](gilbreath_two_maximal_panel_exits_loss_parity_at_meeting_20261215.md) and the two-rail interval idea behind [the exact single-collar decoder](gilbreath_actual_prime_exit_quotient_and_exact_survival_20261215.md). Instead of keeping just the attainable final heights, retain their exact multiplicities. This allows counting zero meetings, not merely testing whether zero is in the support.

Fix an interior half-gap modulus M and choose a nonzero residue r with 2r≠M and 1≤r<M. On the two rails ±r mod M write the incoming height uniquely as |Mk+r| for an integer k. A core-origin driver Ma acts on k by

    k → k−a if k≥0, and k → k+a if k<0.

Thus a mixed winner pattern can be handled without assigning independent signs to folds. Let the possible initial k have a nonnegative integer multiplicity function constant on finitely many intervals, zero off those intervals. Treat it as endpoint differences: an inclusive [l,u] of weight w contributes +w at l and −w at u+1.

## Linear complexity in the number of breakpoints

At each driver, split the step function at k=0. Translate the left part by +a and the right part by −a, then add them pointwise. More than one input can land at the same output, so overlapping intervals **add weights**, not take a union or maximum. Away from the cut, every endpoint impulse translates just once. The artificial cut can create at most two endpoint impulses (including the possibility that 0 was already a genuine endpoint). Hence an inventory starting with B endpoints has at most B+2t after t steps. Repeated contributions at the same endpoint are added and zero impulses discarded. Each update can be implemented by a sweep and merge of the two ordered lists.

For two collars with different residue magnitudes mod ±M, equality is impossible. Otherwise choose a common representative r; if the other uses M−r, convert its k to −k−1. If the input inventories are a **Cartesian product** with multiplicative weights, the total weight of exact zero meetings is the dot product of the two pushed multiplicity functions. It is computed by an interval overlap sweep, multiplying weights times the length of each overlap. It is essential that the two input inventories really are independent choices in this counting model: distinct joint inventories can have the same marginals but different collision counts. On the actual prime tape the rule is an exact conditional decoder, not an independence or distribution claim.

## Exact control using a real core, with an explicitly widened inventory

Use the six-prime core beginning at 7,793 from the [mod-six meeting replay](gilbreath_two_maximal_panel_exits_loss_parity_at_meeting_20261215.md), with half-gaps (12,3,3,6,6). Divide its end-driver lists by three: left (4,3,3,2,2), right (2,0,1,0,2). The actual two exterior half-gaps are 2 and 7, which meet at height 4. For a diagnostic independent inventory, allow left heights 2,5,…,20 and right heights 1,4,…,19. These are k=0,…,6 and k=−7,…,−1 on the common r=2 rail. Both push-forwards have weights 3,1,1,2 at k=−2,−1,0,1. There are 4 possible equal output states but **15** input pairs meeting at zero, out of 49. The additional input heights are hypothetical, not newly identified consecutive primes.

The older [marked interval-flux register](https://github.com/eliottcassidy2000/math/blob/75cde8fb2a9c1b1b8d533ee638e2c3e0b7396caa/research/sparse_interval_flux_mod_four_readout.md) suggests transporting endpoint impulses rather than listing positions, while the [feed-swap exact example](gilbreath_real_prime_exit_feed_swap_commutator_20261215.md) cautions that the drivers must stay ordered. The physical arithmetic obstruction is still control of the joint entering heights relative to the prime-2 boundary, not computing the decoder.

## Replay

The finite test compares weighted intervals with entry-by-entry folding, and compares the overlap sweep with direct dot products, for 2,400 seeded driver pairs.

```js
function fold(S,a){const delta=new Map(), add=(x,y,m)=>{if(x>y)return;delta.set(x,(delta.get(x)||0n)+m);delta.set(y+1,(delta.get(y+1)||0n)-m);};
 for(const [l,r,m] of S){if(l<0)add(l+a,Math.min(r,-1)+a,m);if(r>=0)add(Math.max(0,l)-a,r-a,m);}
 const out=[];let p=0,level=0n;for(const [x,d] of [...delta.entries()].filter(([x,d])=>d!==0n).sort((a,b)=>a[0]-b[0])){if(level!==0n)out.push([p,x-1,level]);level+=d;p=x;}
 if(level)throw Error("unbalanced endpoints");return out;
}
const apply=(S,A)=>A.reduce(fold,S);
function dot(A,B){let a=0,b=0,y=0n;while(a<A.length&&b<B.length){const [l,r,w]=A[a],[s,t,v]=B[b];y+=BigInt(Math.max(0,Math.min(r,t)-Math.max(l,s)+1))*w*v;if(r<t)a++;else b++;}return y;}
let seed=98172,rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>9)%n;};
function check(S,A){const F=apply(S,A),m=new Map(),expected=new Map();
 for(const [l,r,w] of S)for(let k=l;k<=r;k++){const z=A.reduce((u,a)=>u>=0?u-a:u+a,k);m.set(z,(m.get(z)||0n)+w);}
 for(const [l,r,w] of F)for(let k=l;k<=r;k++)expected.set(k,w);
 if(m.size!==expected.size||[...m].some(([k,v])=>expected.get(k)!==v))throw Error("weighted pushforward");
 return F;
}
for(let i=0;i<2400;i++){const C=()=>[[-21,-12,BigInt(1+rnd(10))],[-4,2,BigInt(1+rnd(10))],[4,7,BigInt(1+rnd(10))],[11,21,BigInt(1+rnd(10))]];const A=Array.from({length:rnd(12)},()=>rnd(15)),B=Array.from({length:rnd(12)},()=>rnd(15)),S=check(C(),A),T=check(C(),B);let agree=0n;for(const [l,r,w] of S)for(let k=l;k<=r;k++)for(const [s,t,v]of T)if(s<=k&&k<=t)agree+=w*v;if(agree!==dot(S,T))throw Error("meeting");}
const g=[12,3,3,6,6],A=[],B=[];for(let v=g.slice();v.length;v=v.slice(1).map((x,i)=>Math.abs(x-v[i]))){A.push(v[0]/3);B.push(v.at(-1)/3);}
const L=check([[0,6,1n]],A),R=check([[-7,-1,1n]],B);
if(dot(L,R)!==15n)throw Error("calibrated panel");
```
