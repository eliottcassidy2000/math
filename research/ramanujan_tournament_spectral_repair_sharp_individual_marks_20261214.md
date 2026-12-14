# The exact individual-mark repair budget of registered spectra

The [two marked matching construction](https://github.com/eliottcassidy2000/math/commit/e543137257ac7683d270d44af58e3016faf619f1) repairs the uniform spectra by connecting the row and column vertices. If the extra observations may instead be **individual labeled entries** and the unknown matrix is binary, connectivity is more than is needed. For every n≥2 the exact worst-case budgets after the full registered spectral bank are
```
fixed individual entry bank:  2n − 1 − floor(n/2) = ceil(3n/2) − 1;
adaptive individual entries: n.
```
For n=1 the spectrum already identifies the entry. This does not change the optimum for whole-matchings as the unit of cost.

## Exact graph criterion

Convert the marked entries to edges of a bipartite graph on the n row and n column vertices, counting all isolated vertices as components. A fixed edge bank identifies **every** binary matrix from its uniform spectra if and only if:
1. no nonempty proper union of components contains equally many rows and columns;
2. at most one row and at most one column are isolated.

Use the [full binary spectral-fiber classification](https://github.com/eliottcassidy2000/math/blob/a3f6c2cab7bbb15b630561ac4ac1b795e567ab0e/research/ramanujan_tournament_registered_spectrum_complete_binary_fibers_20261214.md). Any remaining pair that differs by changes confined to rows (or columns) must exchange at least one full row with one empty row, and all entries of those two changed rows differ. This can hide exactly when at least two rows are isolated. The only other possible differences, including a full-row vs full-column confusion, are the two opposite rectangles. If the row high class is R and the column high class is C, then |R|+|C|=n, and marks can only be in the cross blocks R×Cᶜ and Rᶜ×C. Thus R together with Cᶜ is a nonempty proper balanced union of components. Conversely any such union gives a hidden two-rectangle twin: put ones only in Rᶜ×Cᶜ in one board and only in R×C in the other. The unchanged cross blocks are zero (hence regular), their spectra agree by the fiber theorem, and the marks avoid both changed rectangles. Two isolated rows or columns likewise hide a pair of different one-full-row or one-full-column boards. This proves exactness.

## Sharp nonadaptive count

If a feasible graph has k≥2 components, give each its (row count minus column count). These are nonzero integers summing to zero with no proper nonempty zero-sum submultiset. Write S for the sum of the positive values. The strictly increasing prefix sums of the positive values, excluding their last sum S, and of the absolute negative values, excluding both the initial 0 and last S, are disjoint in {0,…,S−1}. Otherwise the coincident prefixes balance a proper union. Thus S≥k−1. There is at most **one isolated vertex total**, because an isolated row and an isolated column would balance a proper union (and two isolates of the same type already violate criterion 2). Every non-isolated component uses at least one row and one column. Counting rows, n≥S+k−1≥2k−2. Hence k≤floor(n/2)+1, also true when connected, and the number of marked edges is at least 2n−k.

For equality let h=floor(n/2). Use h components of imbalance +1 (one isolated row, and h−1 trees with two rows and one column each) and one tree of imbalance −h (one row and h+1 columns). This uses 2h rows and 2h columns. If n is odd add a row and a column to the last tree with two edges. It preserves the imbalance. The component multiset (+1 repeated h, −h) has no proper balanced union, so the forest attains the bound. This shows why an optimal binary repair can be disconnected: a component count with an irreducible imbalance profile leaves no allowed two-rectangle move.

## Adaptive individual reads

A nondegenerate fiber has size at most two, so one distinguishing entry settles it. If a degenerate fiber consists only of rearrangements of constant rows (or columns), read one entry per variable row (or column) except the last; the total determines the last one. The remaining case is the family of boards with k full rows or k full columns, 0<k<n. Read n−1 diagonal entries to learn the set of full indices (whether row or column). At a 1 index i and 0 index j one more read of (i,j) determines which orientation. This costs at most n. For the lower bound take the same fiber with k=1. Every queried entry eliminates at most two of its 2n possibilities on a zero answer, and an all-zero path of length n−1 still has at least two completions. Thus n is sharp.

The motif transfer is a marked bipartite graph with **component balance** replacing raw connectivity. The binary restriction is essential, since a real row-plus-column gauge need not take only the two levels required by the rectangles. This is a dictionary at finite marked seams, not an unmarked reconstruction theorem.

## Replay

The replay compares the component criterion with every actual fiber difference through order three, and enumerates all 65,536 mark graphs at order four.

```js
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];}
function det(A){if(!A.length)return 1;let z=0;for(let j=0;j<A.length;j++)z+=(j%2?-1:1)*A[0][j]*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j)));return z;}
function inv(A){
 const n=A.length, R=A.map(r=>r.reduce((s,x)=>s+x,0)), C=R.map((_,j)=>A.reduce((s,r)=>s+r[j],0)), z=R.reduce((a,b)=>a+b,0);
 const c=R.map(x=>n*x-z),b=C.map(x=>n*x-z);
 return {key:JSON.stringify([z,A.flatMap((r,i)=>r.map((x,j)=>n*n*x-n*R[i]-n*C[j]+z)),c.flatMap(x=>b.map(y=>x*y))]),live:c.some(Boolean)&&b.some(Boolean)};
}

const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
function graph(n,E){
 const rows=Array(2*n).fill(0),C=[];
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(E>>(i*n+j)&1){rows[i]|=1<<(n+j);rows[n+j]|=1<<i;}
 let state=(1<<(2*n))-1,rIso=0,cIso=0;
 for(let i=0;i<2*n;i++)if(!rows[i]){if(i<n)rIso++;else cIso++;}
 if(rIso>=2||cIso>=2)return false;
 while(state){
  let queue=state&-state,a=0;state^=queue;
  while(queue){const u=queue&-queue,i=31-Math.clz32(u);queue^=u;a|=u;const w=rows[i]&state;queue|=w;state^=w;}
  C.push(pop(a&((1<<n)-1))-pop(a>>n));
 }
 for(let s=1;s<(1<<C.length)-1;s++)if(C.reduce((z,x,i)=>z+(s>>i&1?x:0),0)===0)return false;
 return true;
}
function test(n){
 const G=new Map(),diff=new Set();
 if(n<=3)for(let s=0;s<1<<(n*n);s++){
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(s>>(n*i+j))&1));
  const z=inv(A).key,k=G.get(z)??[];for(const u of k)diff.add(u^s);k.push(s);G.set(z,k);
 }
 let min=n*n,found=0,total=0;
 for(let E=0;E<1<<(n*n);E++){
  const ok=graph(n,E);
  if(n<=3&&ok===[...diff].some(D=>!(D&E)))throw Error('criterion');
  if(ok){total++;const k=pop(E);if(k<min){min=k;found=0;}if(k===min)found++;}
 }
 return [n,min,found,total];
}
const result=[2,3,4].map(test);
if(JSON.stringify(result)!==JSON.stringify([[2,2,4,9],[3,4,81,328],[4,5,96,51701]]))throw Error('mark budget');
console.log(result);
```
