# Dependent reads before the basis beat the tree-first constant

The [sharp tree-first result](kaczynski_zero_margin_tree_basis_sharp_adaptive_overhead_20261212.md) gives leading overhead \(2\sqrt{2n}\) once a full information basis has already been read. This restriction is substantive. Over any nontrivial finite abelian group, one wrong coordinate on an \(n\)-by-\(n\) zero-row/column-sum array can be corrected with
\[
 (n-1)^2+2\sqrt n+O(\log n)
\]
adaptive coordinate reads. This is an unrestricted **upper bound**; no matching unrestricted lower bound is claimed. As usual orient the complete bipartite graph from row vertices to column vertices and regard the array as a conserved flow. Entire original values, not just surviving equivalence classes, are recovered.

## Peel a star and test before choosing the remaining basis

Maintain a completely unread complete bipartite remainder. Previously peeled pieces are stars, with all external edges already read and verified as described below. Partition the remainder into a star A and the still-complete component B. Read all cross edges in this cut, selecting one as the final bridge check. Summing signed outward reports of A (including already known edges to older pieces) must give zero. A single wrong report in this batch violates that sum, and no single error could survive a previous clean cut. If the sum is zero, leave all internal star edges unread and continue.

At the first nonzero sum, reread the bridge once. If correction makes the sum zero, the lie was on the bridge and is spent. There are no other faults. Otherwise the lie was on an earlier cross edge of this batch; the nonzero syndrome gives its signed value. The two unknown endpoints are now one in A and one in B.

To locate them, choose a spanning tree **now**, independently in each piece, and truthfully read its internal non-tree edges. Fix one of the trees. For any edge in it, query the edge and sum the boundary of one side of its cut. All other boundary cells were already read; this sum reports whether the piece's erroneous cross edge has its endpoint on that side. Thus all endpoint tests are truthful vertex-search cuts. The star A requires at most its leaf count \(l\) tests. We keep the two color sizes in B within ratio two so B admits a spanning tree of maximum degree three: alternate along a path using both colors equally, then attach any surplus vertices to distinct vertices of the minority color. Probe at most three branches at a centroid of the surviving candidate component, then recurse into the indicated branch. This takes \(O(\log n)\) queries, including an \(O(1)\) check for the centroid itself. If there is only one vertex in a piece, no search is needed. The two endpoints locate the wrong cell, and its correction follows from the signed syndrome. Complete the remaining forest from its known margins by leaf elimination.

The rank accounting is exact. A cut with x cross edges splits one connected graph into two connected pieces and decreases the cycle rank by x−1, so the first x−1 batch reads charge to the information basis. Only the last bridge spends one extra query. If a cut detects the error, the still-unread internal non-tree edges are exactly the remaining needed basis reads (older star pieces have zero cycle rank). Endpoint searches and the one repeated read are extra. Thus a failure at stage i costs at most \((n-1)^2+i+l+O(\log n)\), and a clean transcript costs the dimension plus the number of stages.

## Schedule with leading coefficient two

Set \(a=\lceil\sqrt n\rceil-1\). Use pairs \(j=1,\ldots,a\) of peels, one of each center color, both with the same leaf count \(l_j\). Set
\[
 l_1=n-a^2-1,\qquad l_j=2(a-j+1)\quad(2\le j\le a).
\]
These are nonnegative, \(l_1\le2a\), and the pairs remove exactly \(n-1\) vertices of each color (each pair consumes \(l_j+1\) of each), leaving the final single edge. For \(j\ge2\), putting \(t=a-j+1\), the common pre-pair color size is \((t+1)^2\), and \(2l_j\le(t+1)^2\) because \((t-1)^2\ge0\). Also \(2l_1\le n\) follows from \(n\le(a+1)^2\). Therefore after the first peel of any pair, the complete remainder has color sizes within ratio two; after the second they are equal again. These inequalities also ensure each proposed star is available, including \(l_1=0\).

Every stage \(i\) of pair j satisfies \(i+l_j\le 2j+l_j\le2a+2\); a clean transcript uses exactly \(2a\) bridge checks. This proves the claimed upper budget. The gain is that the second endpoint is searched in a tree chosen **after** the lie is spent, instead of being forced into a second previously reserved star. There is no contradiction with the tree-first lower bound: the earliest bridge checks are dependent reads made while the remaining complete graph still has positive cycle rank.

## Literal replay

The replay tests modular zero-margin inputs in characteristics two and five at every n from 2 through 14. It inserts an error at each possible query on the clean transcript (and tests the clean case), for 1,776 runs. It checks the inferred correction against every observed edge, verifies that the final unknown graph is a forest, and tests the query budget. After a detected discrepancy no lie can occur later, so these cover all relevant fault positions for each layout.

```js
function schedule(n){
 const a=Math.ceil(Math.sqrt(n))-1;
 let R=Array.from({length:n},(_,i)=>i),C=R.map(i=>n+i);
 const steps=[];
 for(let j=1;j<=a;j++){
  const l=j===1?n-a*a-1:2*(a-j+1);
  if(2*l>R.length||R.length!==C.length)throw Error("balance");
  steps.push([[R[0],...C.slice(0,l)],[...R.slice(1),...C.slice(l)]]);
  R=R.slice(1);C=C.slice(l);
  steps.push([[C[0],...R.slice(0,l)],[...R.slice(l),...C.slice(1)]]);
  R=R.slice(l);C=C.slice(1);
 }
 if(R.length!==1||C.length!==1)throw Error("last");
 return steps;
}
function run(n,p,err){
 const grid=Array.from({length:n},()=>Array(n).fill(0)),K=(n-1)**2,mod=x=>(x%p+p)%p;
 let seed=737876;
 const rnd=()=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%p;
 for(let r=0;r<n-1;r++)for(let c=0;c<n-1;c++){
  const x=rnd();grid[r][c]=x;grid[n-1][c]=mod(grid[n-1][c]-x);grid[r][n-1]=mod(grid[r][n-1]-x);grid[n-1][n-1]=mod(grid[n-1][n-1]+x);
 }
 const O=new Map(),key=(u,v)=>u<n?u*n+v-n:v*n+u-n,truev=k=>grid[k/n|0][k%n];
 let q=0;
 function get(k){q++;const x=mod(truev(k)+(q===err?1:0));O.set(k,x);return x;}
 function border(U){
  const S=new Set(U);let val=0;
  for(let r=0;r<n;r++)for(let c=0;c<n;c++)if(S.has(r)!==S.has(n+c)){
   const x=O.get(r*n+c);if(x===undefined)throw Error("unknown border");val+=S.has(r)?x:-x;
  }return mod(val);
 }
 function prepare(W){
  let a=W.filter(x=>x<n),b=W.filter(x=>x>=n);
  if(a.length>b.length)[a,b]=[b,a];
  const E=[];
  if(a.length===1)for(const v of b)E.push([a[0],v]);
  else if(a.length){
   for(let i=0;i<a.length;i++){E.push([a[i],b[i]]);if(i+1<a.length)E.push([b[i],a[i+1]]);}
   for(let i=a.length;i<b.length;i++)E.push([a[(i-a.length)%a.length],b[i]]);
  }
  const tree=new Set(E.map(([u,v])=>key(u,v)));
  for(const u of a)for(const v of b)if(!tree.has(key(u,v)))get(key(u,v));
  const A=new Map(W.map(v=>[v,[]]));for(const [u,v] of E){A.get(u).push(v);A.get(v).push(u);}
  return A;
 }
 function component(A,u,ban,allowed){
  const X=[u],seen=new Set(X);
  for(let j=0;j<X.length;j++)for(const v of A.get(X[j]))if(v!==ban&&!seen.has(v)&&(!allowed||allowed.has(v))){seen.add(v);X.push(v);}
  return X;
 }
 function locate(W,A){
  while(W.length>1){
   const S=new Set(W);
   let v=W.find(v=>A.get(v).every(u=>!S.has(u)||component(A,u,v,S).length<=W.length/2));
   if(v===undefined)throw Error("centroid");
   let next=null;
   for(const u of A.get(v))if(S.has(u)){
    get(key(u,v));
    if(border(component(A,u,v,null))){next=component(A,u,v,S);break;}
   }
   if(!next)return v;W=next;
  }return W[0];
 }
 const a=Math.ceil(Math.sqrt(n))-1,steps=schedule(n);
 for(const [X,Y] of steps){
  const crossed=[];
  for(const u of X)for(const v of Y)if((u<n)!==(v<n))crossed.push(key(u,v));
  crossed.forEach(get);const d=border(X);if(!d)continue;
  get(crossed.at(-1));
  if(!border(X)){prepare(Y);break;}
  const AX=prepare(X),AY=prepare(Y),u=locate(X,AX),v=locate(Y,AY),k=key(u,v);
  O.set(k,mod(O.get(k)-(u<n?d:-d)));break;
 }
 for(const [k,x] of O)if(x!==truev(k))throw Error([n,p,err,k,x,truev(k)]);
 const parent=Array.from({length:2*n},(_,i)=>i),find=x=>parent[x]===x?x:(parent[x]=find(parent[x]));
 for(let r=0;r<n;r++)for(let c=0;c<n;c++)if(!O.has(r*n+c)){const x=find(r),y=find(n+c);if(x===y)throw Error("unknown cycle");parent[x]=y;}
 if(q>K+2*a+3+3*Math.ceil(Math.log2(2*n)))throw Error("budget");
 return q;
}
let checks=0;for(const p of [2,5])for(let n=2;n<=14;n++){
 const clean=run(n,p,0);if(clean!==(n-1)**2+2*(Math.ceil(Math.sqrt(n))-1))throw Error("clean");
 for(let err=0;err<=clean;err++){run(n,p,err);checks++;}
}
console.log({checks});

```
