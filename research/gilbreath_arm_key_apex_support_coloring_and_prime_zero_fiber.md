# The arm-key price for apex support is a coloring problem

The [389–431 example](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md) uses one selective bit. Distinguish [preserving every arm pair](https://github.com/eliottcassidy2000/math/commit/d2448dd90294e8e747fc1413ae19322210e7554f), preserving attainable apex values at each middle difference separately, and preserving only their union. These are not the same minimization.

Fix a middle difference d. Each feasible ordered center z=(x,y) determines nonempty sets L_z and R_z of allowed outgoing arm heights after all non-apex masks. Within a center the arms are independent, and the final mask is a set F. Let D be the set of values to preserve: either the exact apex support at d or the exact apex support over every d. The key map assigns each center a label; matching the labels pools the left and right sets of all centers with the same key. It keeps every center's true contributions automatically.

**Exact key price.** Put an edge between z and w if either cross product L_z × R_w or L_w × R_z gives a difference in F minus D. The minimum number of keys at d is the chromatic number of this graph: such an edge must split keys; conversely a color class introduces only within-center or pairwise cross-center combinations, so no other check is needed. One bit works exactly when this graph is bipartite (including the no-extra-bit case with no edges). For a common key alphabet over d, take the largest chromatic number, since d is kept. This formulation assumes a key for every pre-apex feasible center. If centers producing no allowed apex may be dropped, delete them first; the same formula applies to the remaining centers.

**Sharp scope.** An arbitrary graph on m named vertices occurs in a synthetic zero-difference fiber. Pin the outside seeds to 0 and the middle difference to 0, and give both middle screens the values 2^j, 0≤j<m. Then every center is (2^j,2^j) with both arm values 2^j. Take F={0} together with |2^i−2^j| for graph edges. Distinct unordered pairs have distinct differences: the 2-adic valuation gives the smaller exponent and then the odd quotient gives the larger. The true support is {0}, so the conflict graph is the supplied graph. The encoding has polynomial binary length, and the explicit three-key decision is NP-complete by graph 3-colorability. This uses arbitrary supplied apex masks, not the progression masks of actual centered prime screens.

**A greedy regime.** Suppose L_z=R_z=A_z throughout a fiber and the only goal is not to overstate the true maximum K, before any final mask. A group of centers can share a key precisely when the union of their A_z has diameter at most K. Equivalently the intervals [max A_z−K,min A_z] have a common point. Thus the exact key count is the minimum number of interval stabbing points. Greedily stab the unhit interval with smallest right endpoint at that endpoint; a certificate is the same number of pairwise disjoint triggering intervals. This cap-only statement does not promise exact support through holes.

## Parallel results and what differs

[Shared-mark conflict graphs](https://github.com/eliottcassidy2000/each-problem/blob/ef688f0fa52a29ee4c9efd9957a1fa907a8c9222/gilbreath/shared-mark-conflict-graph-and-multibit-prime-windows.md) independently obtain the per-fiber coloring test and larger prime examples for a zero fiber. [The zero-middle interval coloring](https://github.com/eliottcassidy2000/math/blob/79e7a98e36614bb3eec74bb36740a9722d33c9ce/research/gilbreath_zero_middle_selector_interval_coloring.md) exploits the arithmetic progression in centered masks. The additional distinction here is that genuine values in another fiber erase some conflicts if only the union is needed. The arbitrary-mask hardness proof does not extend to that arithmetic-progression regime. Moreover, [direct guard inequalities](https://github.com/eliottcassidy2000/math/blob/a211780c54487fb7974b62d19d9aea51a065e030/research/nemenyi_gilbreath_pinned_end_apex_guard_and_exact_screen_projection_20261215.md) can evaluate a fiber without this pooling protocol at all.

## A prime window distinguishes the scopes

For 3331, 3343, 3347, 3359, 3361, 3371, 3373, at centered depth two the outer screens are both {0}, the two inner screens and outgoing arm screens are {1,3,5}, and the middle difference and apex masks are {0,2,4}. At d=0 all three diagonal pairs are genuine, but every unequal pairing produces an allowed nonzero difference, giving a triangle and requiring **three keys**. At other d, the true screened apex support already contains 2 (but not 4), so preserving the **union** removes the two distance-2 conflicts and leaves just the distance-4 edge in the zero fiber. That fiber then needs **two keys**, not three. This does not by itself price all other fibers.

Replay below 100,000, centered depths 1–48: 61 eligible zero-ended zero fibers with nonempty compatible center sets and apex mask admitting 0; 18 required more than one bit for separate zero-fiber support, and none required more than one bit at the zero fiber for union support in this sample. Maximum number of zero-fiber centers was 5. These are finite *screen* computations, not a theorem for all actual prime windows or the Gilbreath wall.

```js
const N=100000, mark=new Uint8Array(N), primes=[];
for(let j=2;j<N;j++)if(!mark[j]){if(j>2)primes.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1}
const z=primes.slice(1).map((p,i)=>(p-primes[i])/2);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function S(t,i){let a=z.slice(i,i+t+1),G=a.reduce((g,v)=>gcd(g,v-a[0]),0),b=a.reduce((u,v,j)=>(j&t)===j?u^v:u,0);if(!G)return [0];let ret=[];for(let v=(b&(G&-G))?G:0;v<=Math.max(...a)-Math.min(...a);v+=2*G)ret.push(v);return ret}
function bip(A,edge){let c=A.map(()=>-1);for(let i=0;i<A.length;i++){if(c[i]>=0)continue;c[i]=0;let Q=[i];for(let j=0;j<Q.length;j++){let u=Q[j];for(let v=0;v<A.length;v++)if(edge(A[u],A[v])){if(c[u]===c[v])return false;if(c[v]<0){c[v]=1-c[u];Q.push(v)}}}}return true}
let zeroPanels=0, multi=0, hard=0, hardGlobal=0, ex=null, exG=null,maxwidth=0;
for(let t=1;t<=48;t++)for(let i=0;i+3+t<z.length;i++){
let a=S(t,i),d=S(t,i+3);if(a.length!==1||a[0]!==0||d.length!==1||d[0]!==0)continue;
let B=S(t,i+1),C=S(t,i+2),M=[0,1,2].map(j=>S(t+1,i+j)),L=S(t+2,i),R=S(t+2,i+1),F=S(t+3,i);if(!M[1].includes(0)||!F.includes(0))continue;
let A=B.filter(v=>[C,M[0],M[2],L,R].every(K=>K.includes(v)));if(!A.length)continue;zeroPanels++;
maxwidth=Math.max(maxwidth,A.length);if(A.length<3)continue;multi++;
if(bip(A,(u,v)=>u!==v&&F.includes(Math.abs(u-v))))continue;
hard++;let w={t,i,p:primes.slice(i,i+t+5),B,C,M,L,R,F,A};if(!ex)ex=w;
const G=[];for(let x of B)for(let y of C){let k=Math.abs(x-y),l=Math.abs(x-k),r=Math.abs(y-k);if(M[0].includes(x)&&M[1].includes(k)&&M[2].includes(y)&&L.includes(l)&&R.includes(r)&&F.includes(Math.abs(l-r)))G.push(Math.abs(l-r));}
if (i===468) w.G=[...new Set(G)].sort((a,b)=>a-b); if(bip(A,(u,v)=>u!==v&&F.includes(Math.abs(u-v))&&!G.includes(Math.abs(u-v))))continue;hardGlobal++;if(!exG)exG={...w,G:[...new Set(G)]};
}
console.log({zeroPanels,multi,maxwidth,hard,hardGlobal,ex,exG});
```
