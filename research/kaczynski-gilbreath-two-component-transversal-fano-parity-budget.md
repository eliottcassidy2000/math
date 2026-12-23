# Simultaneous adjacent-span components: exact nonlinear repair and the Fano parity budget

2026-12-23. Extends the single-parameter named-bit certificate b8f760afe66c5c83e7ab766f35d2d23268f1e6a9 and the live-cone parity lane 8935366f00acd9a0f12076857300215792e8d5ba. This is a structural information theorem and an exact finite prime-window census, not a proof of infinite Gilbreath.

## 1. Multiple transport components

Retain neighboring two-half-gap sums except at chosen cuts. Each contiguous component of length at least two has one independent integral parameter t_c: its actual representative half-gaps are a_j, and feasible values are a_j+(-1)^(j-start_c)t_c. The interval is [1-min_even a, min_odd a−1] relative to that component. Thus the full feasible set is the product of the component intervals (positive alternate tapes are not asserted to be prime realizations).

For an actual cold tape t=0, compute the full nonlinear hot set H of offsets where the apex >1, retaining all signs. To certify cold with low prefixes of root bits of depths k_c, it is necessary and sufficient that every hot t has some c with k_c>v2(t_c), taking v2(0)=infinity. Hence only the maximal valuation vectors under coordinatewise comparison matter. For two components the exact optimal total low-bit cost is
  min over k_1 [ k_1 + (1+max_{t in H:v2(t_1)>=k_1} v2(t_2)) ],
with the empty maximum contribution zero and infinity infeasible. This is an explicit finite threshold frontier.

For arbitrary named bits concatenate the root differing-bit masks delta_t=(a_start XOR (a_start+t_c))_c. The minimum Hamming weight hitting every delta_t is the exact offline certificate. No need to identify the actual raw tape; any adaptive algorithm certifying the actual outcome must at least read one such hitting set on that branch.

## 2. Rule 90 parity acquisition as zero-sum partition

Modulo 2, absolute differences are XOR. An output at depth t>=1 starting at coordinate i has parity coefficients binom(t,j-i) mod2. On a component interval [l,h], the coefficient of its parameter bit is
  binom(t−1,h−i)+binom(t−1,l−i−1) mod2
(with out-of-range binomials zero); this is the exact Pascal prefix cancellation. For any list of k named parity outputs, form one k-bit signature column sigma_c for each component. A zero column is irrelevant; a fixed-parity component can also be dropped and its known term added to the constant. Suppose the remaining component parity bits are independent free choices and the total signature XOR is zero, as it is when all components of a full tape with t>=1 are included.

If queries read arbitrary XORs of root pairs, the query graph determines exactly the even subsets inside each of its connected components. Thus it determines all desired output parities iff every query-graph component has XOR-zero signature sum. Equivalently all desired row forms lie in the span of the queried edges. Consequently the optimal number of pair reads is
  s − max #blocks in a partition of the s nonzero signatures into nonempty XOR-zero blocks.
Sufficiency: choose a spanning tree per block. Necessity: each connected component satisfying the condition requires at least size−1 edges. Ignoring zero signatures never hurts. Adaptive exact querying on all assignments does not reduce the worst-case budget: on the zero transcript the queried edge span must already include every target form, else a kernel vector would change an output. Unrestricted XOR forms instead cost exactly rank of the signature matrix; individual root reads cost s. If some component parity is fixed and dropping it makes the remaining total XOR nonzero, include a virtual zero anchor, or distinguish the fixed known translation; the pair-only unanchored problem in that case cannot recover an odd-weight form.

The maximum zero-sum block count greedily pairs equal signatures without loss: if equal copies occur in separate zero-sum blocks, remove them and merge the two remainders (their XOR is zero), replacing the original two blocks by this union and the equal pair. If in one larger block, split the equal pair off. Thus all equal pairs may be extracted; the remaining signature set consists of DISTINCT nonzero vectors and still XORs to zero.

For k=1,2,3 this gives a completely explicit read budget. If P=sum floor(n_sigma/2) and the distinct remainder has size d, optimal pair cost = P+d−c(d). For k=1 only d=0 is possible; for k=2 d=0,3 with c=0,1. For k=3, d=0,3,4,7 with c=0,1,1,2 (a Fano line and its four-element complement partition the seven signatures). This is an exact 3-to-5 resource jump, not a heuristic numerical echo.

### Literal Fano fixture in the difference triangle

Take seven independent root bits and three parity outputs (start index, depth) (0,3),(2,3),(1,5). Their signature columns in order are
  1,5,7,3,2,6,4
as 3-bit integers. All seven nonzero signatures occur exactly once, so the desired outputs have rank3, require exactly FIVE arbitrary pair XOR reads, and require seven individual reads. The Fano line {1,2,3} of columns and complementary four-set give a 2-edge and a 3-edge tree. The same example holds at every dyadic dilation D=2^q: take seven consecutive components of length D with adjacent sums retained within each component, and output (0,3D),(2D,3D),(D,5D). By Frobenius (1+X)^(tD)=(1+X^D)^t mod2, signatures are exactly the same if each component has both parity choices in its feasible interval. This is a structural parity read theorem at arbitrary scale; it does not require asserting that synthetic tapes at all scales are prime tapes.

## 3. Actual two-component prime census through 10^6

Use w=5 with cut after 2 half-gaps and w=9 with cut after 4. Enumerate all positive alternatives in the two-parameter rectangle and all named bit masks. Among actual-cold windows with ambiguous rectangle:
- w=5: 34,332; cold for all parameter pairs: 372; strict savings of named bits over low prefixes in 25,273; both components necessarily need some raw read in 27,662 (hot offsets on both coordinate axes). Savings 0,...,6 counts among nonempty hot sets: 8687,12270,8996,3193,744,60,10.
- w=9: 52,818; cold all: 6671; strict named saving 24,174; reads in both components necessarily needed in 19,197. Savings histogram 21973,16027,6273,1561,262,48,3.
An actual cold five-gap witness 110711,110729,110731,110749,110753,110771 has half-gaps (9,1,9,2,9), parameter rectangle [-8,0]×[-8,1]. Minimum low-prefix budget is 8 (4+4), but the single weight-eight bit at EACH root (both nine) certifies cold with just TWO bits, leaving six alternative tapes. There are hot axial offsets -8 on each root, so neither component can be ignored. Both root high bits fixed makes every feasible t in [-1,0]×[-1,1], all cold.

For these w=2^k+1 the apex parity difference is t1 XOR t2 because only its endpoint coefficients survive modulo two. A *supplied* parity lane therefore filters all hot offsets of odd t1+t2. If not supplied, one pair XOR costs one query. Reoptimizing the transversal among the same-parity hot offsets gives:
- w5: supplied parity strictly saves in 19,581 nonempty-hot windows, certifies on its own in 778, and paying one XOR still strictly saves total raw-bit budget in 4181.
- w9: supplied parity strictly saves in 24,176, certifies on its own in 7518, and paying its cost still strictly saves in 6108.
Actual prime block 379,383,389,397,401,409,419,421,431,433 (w9, split4) has hot offsets (-1,2),(0,3),(1,4), all opposite parity. With no parity lane two named bits are necessary; a single XOR of the root parities certifies cold, without recovering either raw root.

## Exact replay (census)

```js
const N=1000000, sieve=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!sieve[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)sieve[j]=1}
let g=[];for(let i=2;i<p.length;i++)g.push((p[i]-p[i-1])/2);
function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
function apex(v){for(let n=v.length-1;n>0;n--)for(let i=0;i<n;i++)v[i]=Math.abs(v[i+1]-v[i]);return v[0]}
function bounds(a,s,e){return [1-Math.min(...a.slice(s,e).filter((_,i)=>i%2===0)),Math.min(...a.slice(s,e).filter((_,i)=>i%2===1))-1]}
function v2(t){if(!t)return 99;let n=0;while(t%2===0){t/=2;n++}return n}
function min(edges,upper){
 if(!edges.length)return 0;let best=upper+1;
 edges=[...new Set(edges)].sort((a,b)=>pop(a)-pop(b));
 edges=edges.filter((x,i)=>!edges.slice(0,i).some(y=>(x&y)===y));
 function rec(rem,d){if(!rem.length){best=Math.min(best,d);return}if(d+1>=best)return;
  for(let x=rem[0];x;x&=x-1){let b=x&-x;rec(rem.filter(z=>!(z&b)),d+1)}}
 rec(edges,0);return best;
}
for(let [w,s] of [[5,2],[9,4]]){
 let amb=0,cold=0,save=0,both=0,paid=0,freeSave=0,freeOnly=0,hist={};
 for(let i=0;i+w<=g.length;i++){
  let a=g.slice(i,i+w);if(apex(a.slice())>1)continue;
  let [l1,h1]=bounds(a,0,s),[l2,h2]=bounds(a,s,w);
  if((h1-l1+1)*(h2-l2+1)<=1)continue;amb++;
  let b1=32-Math.clz32(a[0]+h1),b2=32-Math.clz32(a[s]+h2);
  let hot=[],raw=[],par=[];
  for(let t=l1;t<=h1;t++)for(let u=l2;u<=h2;u++){
   let v=a.map((x,j)=>x+(j<s?((j&1)?-t:t):(((j-s)&1)?-u:u)));
   if(apex(v)>1){hot.push([t,u]);let m=(a[0]^(a[0]+t))|((a[s]^(a[s]+u))<<b1);raw.push(m);if((t+u)%2===0)par.push(m)}
  }
  if(!hot.length){cold++;continue}
  let low=Infinity;for(let x=0;x<=b1;x++){
   let v=-1;for(let [t,u] of hot)if(v2(t)>=x)v=Math.max(v,v2(u));
   let y=v<0?0:v+1;if(y<=b2)low=Math.min(low,x+y)
  }
  const best=min(raw,low),free=min(par,best);
  if(best<low)save++;if(hot.some(([t,u])=>!t)&&hot.some(([t,u])=>!u))both++;
  hist[low-best]=(hist[low-best]||0)+1;
  if(free<best)freeSave++;if(!free)freeOnly++;if(free+1<best)paid++;
 }
 console.log({w,amb,cold,save,both,hist,paid,freeSave,freeOnly});
}
```
The two-component exact search and parity-filter pass were executed independently. Archive links: the pictured Young-boundary first-crossing model (retain a named component rather than one envelope), Rule90/K4 XOR geometry (pair-read graph), and the Fano/Petersen three-to-five transition (actual seven-signature zero-sum blocks). The proof retains the full nonlinear hot set while optimizing only the requested observable. It supplies a precise information budget for joint components and the parity lane, but does not assert infinitely many prime tapes are cold.
