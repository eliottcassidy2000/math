# Symmetric return gauge: first five-wheel cycle needs 180 gaps, not 156

The [small-height prime peel](https://github.com/eliottcassidy2000/math/blob/db2106cb724ab0a40a8f2510d07f5c1062efe445/research/gilbreath-primes-dividing-small-height-exact-clock.md) leaves nine low states at cap 291. In that quotient, the **shortest** guarded repeat at heights (15,162) has **180 half-gaps**, and the shortest *guard-free* modular return with the same peeled low progression has **156**. At cap 153, heights (15,96), both minima are **28**. These are exact cycle lengths for the prescribed wheels and height pairs, not finite-word lengths or actual prime realizations.

## One parity chart and symmetric edge gains

Let x_j=x₀+aj be the allowed low lattice, where 0≤j≤d, and b is the big difference height. A pair has order bit e and starts at P, with midpoint P+2x_j+2be and end P+4x_j+2b. Each move changes j by ±1 and toggles e. Hence e−j mod 2 is a constant **chart**, not a dynamic coordinate. The reference change
```
Y=P+2x_j
```
makes the residue increment between consecutive low states j,k equal to
```
Y_next−Y = 2(x_j+x_k)+2b,
```
which is *symmetric* in the traversed edge. All three physical guard reads at a node are now Y−2x_j, Y+2be, and Y+2x_j+2b. Integer comparison is preserved: the reference change is not division by a unit at infinity or a marginal prime-count read.

Only one parity chart needs a cycle search. Reverse a path and negate its physical endpoint values; at each pair this changes e to 1−e and Y to −Y−2b. The endpoint and midpoint tests become negatives of the same original reads, with the two endpoints swapped. Symmetry of the edge gain gives the new forward transport. This reverses the word but does not claim that any positive prime sequence reverses to another positive sequence.

## Exact return support from an edge-multiplicity staircase

A closed low walk of 2m pair transitions traverses each edge j↔j+1 equally often in both directions. Let n_j be the number in either direction. Its prime-unit advance is
```
S = 2m(4x₀+2a+2b) + 8a A,    A=Σ j n_j,    Σ n_j=m.
```
In particular this carry is insensitive to ordering, but the prime guards are not. If the starting low is the bottom j=0, nonzero n_j must form an initial interval of length h≤min(d,m), and every such strictly positive vector with sum m is realizable: traverse out and back once, inserting n_j−1 back-and-forth detours when first at edge j. Hence the set of A for a given h is exactly the interval
```
[h(h−1)/2, h(h−1)/2+(m−h)(h−1)].
```
All intermediate values come from choosing each extra index in 0,…,h−1. These intervals join without a gap (for successive h, the difference between the next lower and previous upper endpoints is at most one). Thus the overall range has no holes. For fixed h= min(d,m), the maximal A is (h−1)(m−h/2). Modulo any unpeeled odd p∤a, once this upper limit is at least p−1, **every** normalized return residue occurs at one prescribed even pair length. For the nine low states, m=4,5,6,7 suffice for p=7,11,13,17 respectively. This applies before marking the endpoints; the prime guards can make the actual graph sparse or acyclic.

For a cycle not based at the bottom, n_j has any connected consecutive support and the same advance formula holds. In particular at (15,162), x₀=9, H=291, the guard-free period must have S a multiple of 60,060: S is divisible by 4, and the odd wheel primes are 3,5,7,11,13. Also S≡60m mod 120. Since the maximum edge gain is 810, if m≤38 then S≤76·810, permitting only S=60,060. It would require odd m, but m≤37 gives S≤74·810=59,940. The first possible m is 39. At m=39, put n₆=26, n₇=13 and all other n_j=0, giving A=247 and precisely S=60,060. This is a bare 4m=156-gap walk satisfying the arithmetic return, with no claim of guard viability.

At (15,96), x₀=12, H=153, S must be a multiple of 4,620 and again S≡60m mod 120. The maximum edge gain is 390, so m≤6 admits only S=4,620 at m=6 by the size bound, but that residue requires m odd. At m=7 take n₀=2,n₁=3,n₂=2 (A=7), which gives S=4,620. The guard-free minimum is therefore 28 gaps.

## Exact guarded search

For (15,162) use modulus 7·11·13 after peeling 3 and 5. One parity chart has only one nontrivial strongly connected component, with **114 states**. Shortest directed cycles have **90 pair transitions**, hence 180 gaps. In the same wheel the (15,159) chart has no directed cycle. For (15,96) on the wheel through 11, there is one nontrivial component of 42 states; its shortest cycle has 14 pair transitions, hence 28 gaps. In each case the graph accounts for both middle and boundary reads and is exactly lifted to the original wheel by the [peeled starting residue classes](https://github.com/eliottcassidy2000/math/blob/db2106cb724ab0a40a8f2510d07f5c1062efe445/research/gilbreath-primes-dividing-small-height-exact-clock.md). The figure 180 had been a [constructed upper witness](https://github.com/eliottcassidy2000/math/blob/ac6cc48afc0df4e2bebbe3bb059d5ebb5b9b2370/research/gilbreath-high-plateau-five-prime-first-repeat-cap291.md); the BFS over every possible cycle root makes it an exact minimum.

The [root-perspective atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) suggested the change of reference at every low vertex. The [guarded Ferrers allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) distinguishes transport counts from guards sensitive to order: the n_j give the first, not the second. [Clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) motivates comparing the bare arithmetic shift with the first physically guarded return, which agree at 153 and differ by 24 gaps at 291.

```js
function shortest(a,b,H,x0,ps){
 const d=Math.floor((H-b-x0)/a)+1,W=ps.reduce((n,p)=>n*p),N=d*W,ok=new Uint8Array(W);
 const m=(z)=>(z%W+W)%W;for(let r=0;r<W;r++)ok[r]=ps.every(p=>r%p);
 // Solve one parity chart; reversed, negated visits give the twin chart.
 const A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]);
 for(let j=0;j<d;j++)for(let r=0;r<W;r++){
  const x=x0+a*j,e=j%2;if(!ok[m(r-2*x)]||!ok[m(r+2*b*e)]||!ok[m(r+2*x+2*b)])continue;
  for(const k of [j-1,j+1])if(k>=0&&k<d){
   const y=x0+a*k,z=m(r+2*(x+y)+2*b),ee=k%2;
   if(!ok[m(z-2*y)]||!ok[m(z+2*b*ee)]||!ok[m(z+2*y+2*b)])continue;
   const s=j*W+r,t=k*W+z;A[s].push(t);B[t].push(s);
  }
 }
 const order=[],seen=new Uint8Array(N);
 function forest(s){seen[s]=1;for(const u of A[s])if(!seen[u])forest(u);order.push(s);}
 for(let s=0;s<N;s++)if(!seen[s])forest(s);
 const label=new Int32Array(N).fill(-1),comps=[];
 for(let i=order.length-1;i>=0;i--){const s=order[i];if(label[s]>=0)continue;const stack=[s];label[s]=comps.length;for(const u of stack)for(const v of B[u])if(label[v]<0){label[v]=comps.length;stack.push(v);}comps.push(stack);}
 let best=1e9,cert=null,starts=0;const stamp=new Uint32Array(N),dist=new Uint16Array(N),pre=new Int32Array(N),Q=new Int32Array(N);
 for(const C of comps)if(C.length>1)for(const s of C){starts++;
  let qh=0,qt=0;Q[qt++]=s;stamp[s]=starts;dist[s]=0;
  while(qh<qt){const u=Q[qh++],D=dist[u]+1;if(D>=best)break;
   for(const v of A[u])if(label[u]===label[v]){
    if(v===s){best=D;cert=[];let x=u;while(x!==s){cert.push(x);x=pre[x];}cert.push(s);cert.reverse();break;}
    if(stamp[v]!==starts){stamp[v]=starts;dist[v]=D;pre[v]=u;Q[qt++]=v;}
   }
  }
 }
 const j=cert?.map(n=>Math.floor(n/W)),x=j?.map(j=>x0+a*j);
 const gaps=x?.flatMap((y,i)=>j[i]%2?[y+b,y]:[y,y+b]);
 return {d,W,starts,comps:comps.filter(c=>c.length>1).map(x=>x.length),best:cert?best:null,startsAt:cert?.[0],gaps,advance:gaps?.reduce((s,h)=>s+2*h,0)};
}
const a=shortest(15,162,291,9,[7,11,13]);
const b=shortest(15,159,291,3,[7,11,13]);
const c=shortest(15,96,153,12,[7,11]);
if(a.starts!==114||a.comps.join()!=="114"||a.best!==90||a.advance!==60060)throw Error("291");
if(b.best!==null)throw Error("false cycle");
if(c.comps.join()!=="42"||c.best!==14||c.advance!==4620)throw Error("153");
```
