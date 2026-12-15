# Count every fault-tolerant named pin bank, not just the cheapest

**Proved for the residual Pascal gauge with trusted cube products.** Extend the clean pin count and [the minimum-price decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/notes/chowla-orientation-pins-exact-interval-width-and-cost-decoder.md). Distinct physical addresses can have the same orientation residue. Give each physical address u a weight w_u. For any requested distance D≥1 the recursion below computes

    Z(z) = Σ_{physical subsets A with distance at least D} z^|A| ∏_{u∈A} w_u.

With strictly positive weights, the lowest nonzero degree finds the first feasible size; its coefficient weights all size-optimal banks. Set every weight to one for the unweighted count, or allow zero weights to remove addresses from the weighted support. This counts actual subsets without counting a feasible bank more than once. It is about singleton pins only, not two-pin XOR pools or faulty cube products.

## Count exact capped multiplicities

On an address period N=2^k, let C_(N,s) be the span of the first s Boolean mask monomials. For each residue i form (over any coefficient semiring with polynomial addition and multiplication) the product of (1+w_u z) over its physical addresses. Split its coefficients into bins 0,…,D: bin a<D represents exact multiplicity a; bin D represents all multiplicities at least D, without discarding their original size powers of z.

At a recursion level N=2L, combine the corresponding two residues. For every pair of exact capped bins (a,b), multiply their polynomials and add to **one** resulting bin:
* If s≤L, both halves of a gauge agree. Pass the term to bin min(D,a+b).
* If s>L, gauge words are (f,f+bword), where f is arbitrary and bword∈C_(L,s−L). Reject the term if a+b<D; otherwise pass it to bin min(a,b).

Recurse on the L processed arrays at order s in the first case and s−L in the second. At s=0 sum all bins per residue and take the product; at s=N take the product of bin D everywhere. This needs O(ND²) polynomial semiring operations, not O(ND²) bit operations.

For proof, in the unequal-half case a gauge with bword=0 can change just one pair, enforcing the rejected lower bound. Given any nonzero bword, choose f independently per position: the least resulting weight uses the smaller of the two reading weights on each bit in its support. Capping each weight at D preserves the distance-threshold decision. The same argument for the equal-half case uses the sum. At each merge the original inventory splits into disjoint groups; each subset contributes on exactly one pair of bins and hence along exactly one route. By contrast, a minimum-price profile of the form “at least w copies” can give the same subset several routes if sums replace minima. The exact bins are what makes this an enumerator.

This generalizes the count beyond minimum size. For independent address availability probabilities p_u<1, use w_u=p_u/(1−p_u), evaluate at z=1, and multiply by ∏(1−p_u) to get the exact probability that the surviving inventory itself has distance D.

## Closed product for the dense half of a Pascal order band

Write s=Q+r, Q a power of two, Q/2≤r<Q, and P the least power of two at least Q−r. Every weight-two bword is a pair from one class mod P (by the [exact pair classification](chowla_root_orientation_pin_fault_budget_20261215.md)); each such class has at least two positions.

* If D=2t≥2, the known minimum DQ forces each opposite-address pair to have total 2t. Its smaller count cannot exceed t. Since every position has a weight-two partner, both opposite addresses everywhere must have exactly t reads. Conversely this achieves distance 2t. Thus multiply the elementary symmetric polynomial of degree t in the physical weights of each residue.
* If D=2t+1≥3, the minimum DQ+Q−P forces exactly one unboosted low position per class mod P. It has multiplicities (t,t+1) in either order; its partner in the class forces its smaller count to be at least t. Every other low position in the class has multiplicities (t+1,t+1). These profiles suffice because all weight-two bwords meet a boosted position and heavier words have weight at least 3t≥D. For each class sum over its unboosted position and the two orders, multiplying the appropriate elementary symmetric polynomials for every address. Multiply the class factors. If the inventory does not supply these profiles, use the general recursion to determine whether a larger bank works.

For order 13 at distance three and two full physical periods there are four low classes of size two. In each one choose the unboosted low pair (two ways), the lighter side (two ways), and which physical copy contributes on that lighter side (two ways); every other choice is forced. There are **8⁴=4,096** minimum physical banks of 28 singleton pins, realizing **4⁴=256** multiplicity patterns. At distance four the single minimum physical bank is all 32 addresses. These singleton counts do not change the separate [pooled orientation read budget](chowla_order13_optimal_two_pin_taps_and_error_erasure_20261215.md).

## Replay

The JavaScript compares the exact weighted polynomials to physical subset enumeration in 170 varied small inventories, and checks the order-13 examples. The [residue tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) motivates keeping exact occupancy bins; the [old golden-zero block construction](https://github.com/eliottcassidy2000/math/blob/9530b31cc55a038765946f2e7b5e40af40eee0dc/01-canon/theorems/THM-4468-golden-zero-superblocks-beat-golden-amm12592.md) is a second example where independent legal local choices, not just a global capacity, govern composition. A prime-gap cap would couple physical neighbors and invalidate the independent leaf products; no assertion is made about cancellation or the Gilbreath wall.

```js
const plus=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n));
function times(a,b){if(!a.length||!b.length)return [];const z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z;}
function count(inv,s,D){
 const W=inv.map(weights=>{const L=Array(D+1).fill(null).map(()=>[]);L[0]=[1n];for(const w of weights){const R=L.map(v=>v.slice());for(let a=0;a<=D;a++){const b=Math.min(D,a+1);R[b]=plus(R[b],[0n,...L[a].map(x=>x*w)]);}for(let a=0;a<=D;a++)L[a]=R[a];}return L;});
 function rec(A,s){const N=A.length;if(s===0)return A.reduce((z,x)=>times(z,x.reduce(plus,[])),[1n]);if(s===N)return A.reduce((z,x)=>times(z,x[D]),[1n]);
  const L=N/2,B=[];for(let i=0;i<L;i++){const C=Array(D+1).fill(null).map(()=>[]);
   for(let a=0;a<=D;a++)for(let b=0;b<=D;b++){if(s>L&&a+b<D)continue;const j=s<=L?Math.min(D,a+b):Math.min(a,b);C[j]=plus(C[j],times(A[i][a],A[i+L][b]));}B.push(C);}
  return rec(B,s<=L?s:s-L);
 }return rec(W,s);
}
function brute(inv,s,D){const P=Array(inv.flat().length+1).fill(0n),Z=inv.flatMap((a,i)=>a.map(x=>[i,x]));const wt=[];
 for(let c=1;c<1<<s;c++){wt[c]=inv.map((_,x)=>{let z=0;for(let j=0;j<s;j++)if((j&x)===j)z^=c>>j&1;return z;});}
 for(let b=0;b<1<<Z.length;b++){let w=1n,k=0,n=Array(inv.length).fill(0);for(let i=0;i<Z.length;i++)if(b>>i&1){const [x,a]=Z[i];w*=a;n[x]++;k++;}
  if(wt.slice(1).every(v=>v.reduce((s,z,i)=>s+z*n[i],0)>=D))P[k]+=w;}
 return P;
}
let seed=914035;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;};
for(let i=0;i<170;i++){const N=i%3===0?8:4,s=rnd(N+1),D=1+rnd(4),inv=Array.from({length:N},()=>Array.from({length:rnd(3)},()=>BigInt(1+rnd(5))));
 const a=count(inv,s,D),b=brute(inv,s,D);if(b.some((x,j)=>x!==(a[j]||0n)))throw Error("inventory mismatch");
}
const inv=Array.from({length:16},()=>[1n,1n]),p=count(inv,13,3),q=count(inv,13,4);
if(p.findIndex(x=>x>0n)!==28||p[28]!==4096n||q.findIndex(x=>x>0n)!==32||q[32]!==1n)throw Error("order-13 fixture");
```
