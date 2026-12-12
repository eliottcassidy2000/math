# Scalar quotients of p-option valuation trees: exact robust banks

**Dec 12, 2026.** Let p be odd prime, d≥1, and let U be an order-m subgroup of the prime-to-p scalar units in Z/p^d (so m divides p−1). The task is to recover the scalar orbit of an unknown x, not necessarily x itself. A query centered at c reports min(d,v_p(x−c)). This is a finite p-option model extending the [noiseless sign quotient](https://github.com/eliottcassidy2000/math/commit/8309c2289c3079383c96c20aa2c039af8ffdb9b2); it is not a claim about unit symmetries of every elliptic cross-ratio chart.

With t arbitrary wrong reports and s flagged erasures in a **fixed bank**, put R=2t+s+1, q=floor(R/2), and b=R mod 2. Repeated centers are allowed. The exact minimum number of reports is
```
(p^(d−1)−1) [p q+(p−1)b] + C,
C = p q+(p−m)b,  if m<p−1;
C = R,           if m=p−1.
```
In contrast, for any nontrivial U the exact **noiseless adaptive** worst-case number is p−m at d=1, and (p−1)d−1 at every d≥2. In particular enlarging the subgroup can save fixed probes at the zero parent without lowering the deeper adaptive worst case.

## The fixed-bank lower bound and attainment

If two words have different target orbits, their truthful report strings need Hamming distance at least R. Necessity follows by erasing up to s differences and splitting the remaining differences into at most t corrections per word. Sufficiency follows from the triangle inequality on the unflagged coordinates. Words of the same target orbit may have different strings; only pairs from different target orbits matter.

Two distinct leaves with the same prefix of length d−1 are separated only by centers at one of those two leaves. Indeed all other centers give them identical common-prefix lengths. At any nonzero parent, no nonidentity scalar carries one of its leaves to any leaf in the same parent: u−1 is a unit for every nonidentity u, so v_p(ux−x)=v_p(x)<d−1. At the zero parent, the p leaves instead split into the singleton zero and (p−1)/m groups of size m. Thus in a parent, assign nonnegative integer multiplicities w_i to its leaves and require w_i+w_j≥R for leaves in different groups.

For any proper subgroup, m≤(p−1)/2. If the smallest weight a is at most q, all leaves outside that leaf's group have weight at least R−a, and all inside have weight at least a. The total is at least m a+(p−m)(R−a), minimized for a=q over this range. If a>q, all weights are ≥q+1 and the same bound follows. Assigning q copies within one largest group and q+b outside attains p q+(p−m)b. This also proves the p q+(p−1)b budget for each nonzero parent by setting the group size to one. For m=p−1 at the zero parent, the constraints between the singleton zero and each nonzero leaf force a total at least R, attained by R copies of the zero query alone.

Each parent containing p leaves has at least two different target orbits, so its chosen bank has at least R centers. This handles all cross-parent distinctions too: a query centered anywhere in one of two different parents reports at least d−1 for that parent's word, at most d−2 for the other. In particular orbit-equivalent parents cannot share one last-digit bank: different target orbits already occur *within each physical parent*. Summing the sharp parent budgets gives the formula.

## Adaptive worst case

At depth one, all misses can leave the largest group of size m unqueried, and this works in p−m queries. No smaller depth-one bound is possible, because after fewer misses more than m candidates remain.

For an adaptive lower bound at d≥2, answer the first p−2 child probes at the root by misses, even if some probes repeat a child. At least two whole children remain, including a nonzero one. Restrict there; within a nonzero child all suffix words are distinct target orbits, as no nonidentity scalar preserves that first digit. The remaining labelled suffix of depth d−1 needs (p−1)(d−1) probes: per digit an honest adversary answers with misses until only its untested child is left. This proves the lower bound p−2+(p−1)(d−1).

For the upper bound, test the p−1 nonzero children and leave zero implicit. A hit includes the full valuation reply, so it is already the first probe inside that labelled suffix. Labelled search can use any designated first center and still finish in (p−1)(d−1) probes **including** that probe: at each step use the digits of a known positive reply up to its first mismatch, and after misses test all but one remaining child. Thus a hit costs at most (p−1)d−1 in total. If all nonzero children miss, recurse in zero for the same U action one digit shorter. The depth-one saving m−1 is at least one; the induction gives the claimed worst case. No adaptive claim in the presence of lies is made here.

For example, p=7 and d=2 with one incorrect report requires 89 fixed probes at m=3 and 81 at m=6. The noiseless adaptive worst case is 11 in both cases.

## Exact replay

Enumerate integer bank weights at the zero parent, then test the constructed depth-two banks on every pair of distinct scalar orbits, using both valuations and actual order-m unit subgroups:
```js
function label(c,p,m){if(!c)return 0;let h=c;for(let u=1;u<p;u++){let z=1;for(let j=0;j<m;j++)z=z*u%p;if(z===1)h=Math.min(h,c*u%p);}return h;}
function lower(p,m,r){
 let best=Infinity,a=[],nodes=0;
 function go(i,S){
  nodes++;if(S>=best)return;
  if(i===p){best=S;return;}
  let l=0;for(let j=0;j<i;j++)if(label(i,p,m)!==label(j,p,m))l=Math.max(l,r-a[j]);
  for(let k=l;k<=r;k++){a[i]=k;go(i+1,S+k);}
 }
 go(0,0);return [best,nodes];
}
function val(x,y,p,d){let z=Math.abs(x-y),k=0;while(k<d&&z%p===0){z/=p;k++;}return k;}
let opt=0,dist=0;
for(const p of [3,5,7])for(let m=1;m<p;m++)if((p-1)%m===0)for(let r=1;r<=6;r++){
 const q=r>>1,odd=r%2;
 const ordinary=p*q+(p-1)*odd;
 const special=m===p-1?r:p*q+(p-m)*odd;
 if(lower(p,m,r)[0]!==special)throw Error([p,m,r]);
 const d=2,N=p**d;
 const U=[];for(let x=1;x<N;x++)if(x%p){let z=1;for(let j=0;j<m;j++)z=z*x%N;if(z===1)U.push(x);}
 const lab=x=>Math.min(...U.map(u=>u*x%N));
 let bank=[];
 for(let j=0;j<p;j++)for(let k=0;k<p;k++){
  const w=j!==0?q+(odd&&k!==0?1:0):m===p-1?(k===0?r:0):q+(odd&&label(k,p,m)!==1?1:0);
  for(let h=0;h<w;h++)bank.push(j+p*k);
 }
 if(bank.length!==(p-1)*ordinary+special)throw Error('budget');
 for(let x=0;x<N;x++)for(let y=x+1;y<N;y++)if(lab(x)!==lab(y)){
  const n=bank.filter(c=>val(x,c,p,d)!==val(y,c,p,d)).length;
  if(n<r)throw Error([p,m,r,x,y,n]);dist++;
 }
 opt++;
}
console.log({opt,dist});
```
