# Complete affine-border shadow matching, with at most 32768 last-stage matchings

The [affine-border formulation](https://github.com/eliottcassidy2000/math/blob/d7c9dca359b8be1c5de9fe9118727f679fe648ff/research/erdos-tower-rank-six-actual-third-edge-and-affine-border-normalization.md) gives a way to finish an asymmetric search that does not branch over all entries of a sixth matrix. It uses a different chart from the [five-anchor completion](https://github.com/eliottcassidy2000/math/blob/ec705a9dd58cd8160d473263e83fe4eb62f60d2b/research/riemann-tower-rank-six-leg-kernel-two-group.md): here the border between \(V\) and \(X\) is fixed to the identity.

Let \(U\) be a \(d\)-dimensional known slice subspace in the third leg, and let \(D_y(v,x)\) be the known bilinear matrices for \(y\in U\). Suppose all nonzero slices have rank five with distinct kernels on both shores, and every \(I+D_y\) is invertible. Form the bipartite graph on the nonzero \(v,x\) with edges
$$
v\cdot x=1,\qquad D_y(v,x)=0\text{ for every }y\in U.
$$
A completion chooses a perfect matching in this graph (the \(V\)-to-\(X\) right null permutation).

## Exact incidence and completion counts

For fixed \(v\), the image of \(y\mapsto D_y(v,-)\) has dimension \(d-\delta_v\), where \(\delta_v\) is one when \(v\) is a left kernel of a known nonzero slice and zero otherwise. The kernel dimension is at most one by distinctness of the known left kernels. Moreover \(v\cdot-\) is not in this image: a representation \(v\cdot-=D_y(v,-)\) would make \(I+D_y\) singular. Thus the number of neighbors of \(v\) is exactly \(2^{5-d+\delta_v}\). The identical argument applies on the other shore. In particular:
* At \(d=4\), each shore has 48 degree-two vertices and 15 degree-four vertices.
* At \(d=5\), each shore has 32 degree-one vertices and 31 degree-two vertices. Components are paths or even cycles. Every path must have even vertex count, in which case its matching is forced; each cycle independently contributes two choices. A cycle uses at least two of the 31 degree-two vertices on one shore. There are therefore at most \(2^{15}=32768\) perfect matchings, and the list is exact without a tensor search.

For a chosen matching \(K\) let \(W_K\) be the binary span of its tensors \(v\otimes x\). The known slices already lie in \(W_K^\perp\). If \(\dim W_K>30\), no six-dimensional slice space is possible. At \(d=5\) try each new slice in \(W_K^\perp\) modulo \(U\), excluding zero. For any such completed pencil the first border is automatic: the matched \(x\) annihilates the full contraction at \(v\), but \(v\cdot x=1\). In particular every translate \(D_y+I\) is automatically nonsingular. Check that the contractions at all nonzero \(v\) have rank five (not lower) and that the remaining border is consistent by binary elimination. Those tests are sufficient. This gives an exact completion algorithm, not an assertion that a passing five-slice prefix exists or always completes.

## A four-slice seed that cannot be completed

Encode the six rows of a matrix as six binary integers (low bit is the first column). The following independent matrices generate a four-dimensional partial pencil satisfying the known slice-rank and affine-invertibility tests:

```
[0,1,2,4,48,16]
[23,10,40,56,15,50]
[59,13,12,31,44,59]
[30,50,2,40,58,24]
```

Its shadow graph has a perfect matching. Nevertheless every perfect matching has tensor-span rank greater than 30. The following finite verifier takes 510 search nodes. It stops each branch as soon as the span reaches rank 30; at that point a completion of rank at most 30 must use only edges already in the span. An ordinary matching test on that induced edge set checks the entire remaining subtree at once. All 47 such tests fail. This is a local exclusion of the specified seed, not of other four-dimensional prefixes.

```js
const A=[[0,1,2,4,48,16],[23,10,40,56,15,50],[59,13,12,31,44,59],[30,50,2,40,58,24]];
const id=[1,2,4,8,16,32], V=Array.from({length:63},(_,i)=>i+1);
const wt=x=>{let w=0;for(;x;x&=x-1)w++;return w;};
const row=(D,v)=>D.reduce((u,z,i)=>u^((v>>i&1)?z:0),0);
const dot=(u,v)=>wt(u&v)&1;
const rank=(D)=>new Set([0,...V.map(v=>row(D,v))]).size;
const S=Array.from({length:16},(_,i)=>id.map((_,j)=>A.reduce((z,D,k)=>z^((i>>k&1)?D[j]:0),0)));
const K=new Set(), J=new Set();
for(const D of S.slice(1)){
 if(rank(D)!==32||rank(D.map((v,i)=>v^id[i]))!==64)throw Error("slice");
 const left=V.filter(v=>!row(D,v)),right=V.filter(x=>D.every(y=>!dot(y,x)));
 if(left.length!==1||right.length!==1||K.has(left[0])||J.has(right[0]))throw Error("kernels");
 K.add(left[0]);J.add(right[0]);
}
const l=[[],...V.map(v=>V.filter(x=>dot(v,x)&&A.every(D=>!dot(row(D,v),x))))];
const r=[[],...V.map(x=>V.filter(v=>l[v].includes(x)))];
for(const L of [l,r])if(L.filter(v=>v.length===2).length!==48||L.filter(v=>v.length===4).length!==15)throw Error("degrees");
const rows=l.map((L,v)=>new Map(L.map(x=>[x,id.reduce((n,z,j)=>n|((x&z)?BigInt(v)<<BigInt(6*j):0n),0n)])));
const bit=[0n,...V.map(i=>1n<<BigInt(i-1))], all=(1n<<63n)-1n;
const basis=Array(36).fill(0n);let nodes=0,cuts=0;
function reduce(x){for(let k=35;k>=0;k--)if(x>>BigInt(k)&1n){if(basis[k])x^=basis[k];else return [k,x];}return [-1,0n];}
function match(L,R,inside){
 const rr=new Int8Array(64);
 const opts=l.map((xs,i)=>(L&bit[i])?xs.filter(j=>(R&bit[j])&&(!inside||reduce(rows[i].get(j))[0]<0)):[]);
 function go(i,seen){for(const j of opts[i])if(!seen[j]){seen[j]=1;if(!rr[j]||go(rr[j],seen)){rr[j]=i;return true;}}return false;}
 return V.every(i=>!(L&bit[i])||go(i,new Uint8Array(64)));
}
if(!match(all,all,false))throw Error("unenriched graph");
function visit(L,R,dim){
 nodes++;
 if(dim===30){cuts++;if(match(L,R,true))throw Error("low-rank matching");return;}
 if(!L)throw Error("low-rank matching");
 let m=5,Z=null;
 for(const i of V)if(L&bit[i]){const n=l[i].filter(j=>R&bit[j]);if(!n.length)return;if(n.length<m){m=n.length;Z=n.map(j=>[i,j]);if(m===1)break;}}
 if(m>1)for(const j of V)if(R&bit[j]){const n=r[j].filter(i=>L&bit[i]);if(!n.length)return;if(n.length<m){m=n.length;Z=n.map(i=>[i,j]);if(m===1)break;}}
 for(const [i,j] of Z){const [k,x]=reduce(rows[i].get(j));if(k>=0)basis[k]=x;visit(L^bit[i],R^bit[j],dim+(k>=0));if(k>=0)basis[k]=0n;}
}
visit(all,all,0);
if(nodes!==510||cuts!==47)throw Error("census");

```

The cyclic-only and unrestricted asymmetric seven-probe cases remain open.
