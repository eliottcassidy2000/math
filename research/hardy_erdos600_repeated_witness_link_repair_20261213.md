# Erdős #600: equal witness sets can still finance a same-order repair

Start from the [fixed-host atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b916018d3755fd178a3e2aca99aec1d76159ef73/abstract-concepts/farey-odd-link-parity-two-fano-registers.md), which distinguishes local triangle support from simultaneous legality. For the actual extremal problem, the closest input is [Littlewood’s matching and sunflower reduction](https://github.com/eliottcassidy2000/math/blob/78fc80c7c6aad80326d840a007493493b792bbf6/research/littlewood_erdos600_matching_conflict_and_sunflower_20261213.md). Its unresolved case is many eligible nonedges with identical witness sets at a hub, since a sunflower does not distinguish those spokes. The repair below uses old edges among the eligible endpoints to replace, rather than reuse, the common witnesses.

Suppose G has n vertices and every edge has between 1 and b common neighbors. Fix x. Let U consist of nonneighbors y≠x with 1≤|N(x)∩N(y)|≤b+1. Put W equal to the union of their common-neighbor sets, and for w∈W let U_w=U∩N(w). Let S_w be the nonisolated vertices of G[U_w]. Then
```
M_(b+1)(n) ≥ e(G) + |S_w| − (2b+1)|W|.
```
This also holds with U restricted to any particular witness class or other subfamily, defining W from that subfamily in the repair.

**Construction.** Delete the |W| edges xz for z∈W, then discard all edges with no remaining triangle. At most b|W| triangles were destroyed by the first deletions and each loses at most two other edges in cleanup, so the loss is at most (2b+1)|W|; cleanup cannot destroy any remaining triangle. Every old edge among U_w retains its triangle through w. Add all x-y for y∈S_w. The new spoke x-y obtains exactly deg_(G[U_w])(y) pages: no remaining old neighbor of x is adjacent to y, and all nonisolated vertices of U_w are selected. This degree is between 1 and b, because every neighbor counted in it supplies a page of the old edge w-y. Each existing edge between selected leaves gets exactly one additional page. No other edge gets an additional page: a triangle containing one new spoke and an old x-edge would use an old common neighbor from W, all of whose x-edges were removed. Thus all edges are supported at cap b+1.

**The remaining obstruction is measurable.** Now use the *full* eligible set U. Let Z_w consist of nonneighbors z of x with |N(x)∩N(z)|≥b+2 and such that w-y-z is a triangle for some y∈U_w. Every old edge w-y is supported. A chosen third vertex is either another eligible endpoint (which makes y nonisolated in G[U_w]), an old neighbor of x (necessarily in W), or a member of Z_w. For a fixed z the old edge w-z has at most b pages, so the latter two groups account for at most b|W| and b|Z_w| endpoints respectively. Therefore
```
|U_w| ≤ |S_w| + b|W| + b|Z_w|.
```
For an extremizer G at cap b and adjacent gap g this gives
```
b|Z_w| ≥ |U_w| − g − (3b+1)|W|.
```
The sunflower reduction bounds |W| at bounded g. So any large repeated witness class in that regime must be almost independent and send its supporting triangles to many genuinely high-codegree nonneighbors. This excludes the superficially similar case where repeated witnesses are supported by edges internal to the class. Example: join triangles w-y_i-z_i and one extra triangle w-x-v only at w. All 2m spokes at x to the y_i,z_i have the same singleton witness. Deleting the triangle w-x-v and adding the 2m spokes gains 2m−3 edges at cap two.

The remaining task is to repair the high-codegree contacts without increasing the order, or prove that an extremizer cannot concentrate support there. The [full statement](https://www.erdosproblems.com/600) asks separate all-order additive and relative limits. This lemma proves neither, and the Farey orientation result is not a substitute for the undirected extremal question.

## Exact replay
```js

const size=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let cases=0;
for(let n=3;n<=6;n++){
 const V=Array.from({length:n},(_,x)=>x), E=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
 const has=(A,i,j)=>!!(A[i]&(1<<j));
 for(let mask=1;mask<(1<<E.length);mask++){
   const A=Array(n).fill(0), old=E.filter((_,i)=>(mask>>i)&1);
   const add=(B,i,j)=>{B[i]|=1<<j;B[j]|=1<<i;};
   old.forEach(([i,j])=>add(A,i,j));
   const pages=old.map(([i,j])=>size(A[i]&A[j]));
   if(pages.includes(0))continue;
   const b=Math.max(...pages);
   for(const x of V){
    const eligible=V.filter(y=>y!==x&&!has(A,x,y)&&size(A[x]&A[y])>=1&&size(A[x]&A[y])<=b+1);
    const W=eligible.reduce((z,y)=>z|(A[x]&A[y]),0), c=size(W);
    for(const w of V)if((W>>w)&1){
     const Y=eligible.filter(y=>has(A,w,y));
     const S=Y.filter(y=>Y.some(z=>has(A,y,z)));
     const T=A.slice();T[x]&=~W;for(const z of V)if((W>>z)&1)T[z]&=~(1<<x);
     const B=Array(n).fill(0);
     for(const [i,j] of E)if(has(T,i,j)&&(T[i]&T[j]))add(B,i,j);
     if(E.filter(([i,j])=>has(B,i,j)).length<old.length-(2*b+1)*c)throw Error("cleanup cost");
     S.forEach(y=>add(B,x,y));
     if(E.some(([i,j])=>has(B,i,j)&&(!size(B[i]&B[j])||size(B[i]&B[j])>b+1)))throw Error("new cap");
     const Z=V.filter(z=>z!==x&&!has(A,x,z)&&size(A[x]&A[z])>=b+2&&
                has(A,w,z)&&Y.some(y=>has(A,y,z)));
     if(b*Z.length<Y.length-S.length-b*c)throw Error("forced high ports");
     cases++;
    }
   }
 }
}

if(cases!==68004)throw Error("census");
```
