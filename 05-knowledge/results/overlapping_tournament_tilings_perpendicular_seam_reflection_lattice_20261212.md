# Two overlapped tournament tilings and the perpendicular seam

**Proved for marked tournament charts** and arithmetic matrices encoded by them. This is a tensor/graph dictionary plus an integral obstruction, not an identification of naked metagraph classes or an absolute-shtuka construction.

## 1. The literal n+1 / n+2 chart distinction

Fix a Hamiltonian spine on vertices 0,…,n+1. In an order-(n+2) tiling, the free nonspine chord (i,j+2), where 0≤i≤j<n, is the position (i,j) of a closed upper triangle. There are n(n+1)/2 slots. Use one tiling for A_ij with i≤j and a second for A_ji with i≤j. Require agreement on the n short chords (i,i+2). The resulting fiber product of **marked** tiling cubes is literally the n×n matrix cube. Removing the n shared entries leaves precisely the two strict halves, each the chord chart on a spine of order n+1. Thus the enlargement adds n slots to each half but only n independent values to the glued object. Compare [the older tiling square](https://github.com/eliottcassidy2000/math/commit/e5b53d4cdac0b9d702c65c38f382ecffd22dfc18).

Take the perpendicular cut to mean the anti-diagonal of the square. Let J reverse the order of the column ports. Applying the same closed-triangle chart to AJ now glues along A_(i,n−1−i); the slot counts do not change. This is a marked change of chart, not a promise that geometric reflection induces an isomorphism of unmarked tournaments. Compare the repository's [perpendicular half-tiling coordinate analysis](https://github.com/eliottcassidy2000/math/commit/f0e80b4ac42f71af7b7bff0ca01db32bdc3fb1e4).

## 2. What multiplication and closing a diagram mean

Open a matrix edge into input and output ports, with A_ij copies of a directed edge (binary gives none or one). Glue two such spans along the middle ports and count paths. The ordinary and reflected matchings give AB and AJB, respectively. This is the path-span form of the shared-index tensor, and works over counting, Boolean, and modular semirings when interpreted in each semiring. In the reflected coordinates X=AJ the product law throughout that chart is X star Y=XJY. Changing one middle frame independently changes the matching; changing both coherently just changes coordinates. A general ledger stores a frame bit: represent (A,e) by AJ^e. Composition is (A,e)(B,d)=(A(J^e B J^e),e+d mod 2). Thus an isolated turn cannot be erased, but a compatible pair cancels.

Alternatively close the ends of a path span by joining each output to itself or to its partner. The two weighted closed-path reads are tr(A) and tr(AJ). The union of the two closing matchings decomposes into alternating four-cycles, one per reversed pair, plus a doubled edge if there is a fixed center. That union, not the two independent inventories of diagonal entries, records the two-sheet geometry. For several contractions the same closures apply to the resulting product; a seam label is an interface, not an edge weight.

These two trace reads alone do not test whether reflection is a symmetry of the board. For real A the exact joint test is

    tr(AᵀA) − tr(AᵀJAJ) = ½ ||A−JAJ||²_F.

It is zero precisely when AJ=JA; for binary boards it counts disagreeing pairs of positions in the half-turn of the square. It is a positive reflected two-step test, not a consequence of the individual scalar traces. In a J-eigenbasis, a diagonal matrix and a nontrivial upper triangular perturbation with the same diagonal have both families of traces equal for all powers. Only the former commutes with J when the perturbation connects opposite signs.

## 3. When the two sheets really split, and what 2 hides

Allow any involution J with p transposed port pairs and f fixed ports (f=0 or 1 for the perpendicular diagonal). On the symmetry sector AJ=JA, order the two shores of the p pairs, followed by the f fixed ports. Every matrix has the form

    A = [ B  C  V ; C  B  V ; W  W  D ].
    E = [ B+C  V ; 2W  D ],       O = B−C.

Here E acts on the equal-sheet vectors e_left+e_right together with the fixed ports, and O acts on the opposite-sheet vectors e_left−e_right. These are the untwisted and twisted transfers of the folded graph (the fixed port contributes only to E). Products act blockwise on (E,O), and the two closures read tr(E)+tr(O) and tr(E)−tr(O). For a binary A the paired local entries (B+C,B−C) take just (0,0),(1,1),(1,−1),(2,0).

Over the integers the paired-lattice conditions are exact and sufficient:

    E_pair,pair ≡ O (mod 2),       E_fixed,pair ≡ 0 (mod 2).

There are no further conditions. Indeed B and C are respectively the half-sum and half-difference of the first two blocks, and W is half the lower-left block. This also shows the index of the two-sheet image in the full product lattice is 2^(p²+fp). Over any ring in which two is a unit, including odd residue rings and fields of characteristic different from two, the two transfers split freely.

At modulus 2^k, k≥1, the map from reflection-symmetric matrices to the two transfers has an exact kernel: V=D=0, and B=C=2^(k−1)H, W=2^(k−1)L for binary H,L of sizes p×p and f×p. Thus every nonempty fiber has exactly 2^(p²+fp) members, and p²+fp extra bits are necessary and sufficient uniformly at any depth. They can be the highest bits of B and W. This **is an ideal with zero square at every depth**: for k≥2 both factors contain 2^(k−1); at k=1 every product adds two identical terms on the paired shores and hence vanishes in characteristic two. Thus hidden tags carry through later multiplication by left and right actions, but do not multiply one another. For example with two ports I and J give the same two parity transfers mod 2 yet different seam actions. Even the binary input class has a genuine loss there.

This is a reusable finite overlap rule: when two charts differ by a reflection, the two parity pieces encode path propagation, but at the ramified prime their common integral return data is a separate square-zero direction. It gives a concrete trace/transport test for local gluing, not the missing global arithmetic geometry or height estimate.

## Exact replay

Checks the marked chart, defect identity, and binary symmetry sector on all 66,066 square binary boards through width four. It checks a further 99,700 finite symmetric inputs, the exact dyadic fiber sizes, and the square-zero products of the hidden bits.

```js
const mat=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const eq=(A,B)=>JSON.stringify(A)===JSON.stringify(B);
const mul=(A,B)=>mat(A.length,(i,j)=>A[i].reduce((s,x,k)=>s+x*B[k][j],0));
const J=n=>mat(n,(i,j)=>+(i+j===n-1));
const mod=(x,q)=>(x%q+q)%q;
function strip(A){const p=A.length>>1, f=A.length&1,z=p,J=i=>A.length-1-i;
 const E=mat(p+f,(i,j)=>i<p&&j<p?A[i][j]+A[i][J(j)]:i<p?A[i][z]:j<p?2*A[z][j]:A[z][z]);
 const O=mat(p,(i,j)=>A[i][j]-A[i][J(j)]);return [E,O];}
let binary=0;
for(let n=1;n<=4;n++)for(let b=0;b<2**(n*n);b++){
 const A=mat(n,(i,j)=>(b>>(i*n+j))&1), C=mul(mul(J(n),A),J(n));
 const trace=(X)=>X.reduce((z,row,i)=>z+row[i],0);
 let gaps=0, count=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){gaps+=(A[i][j]-C[i][j])**2;count+=A[i][j]*(A[i][j]-C[i][j]);}
 if(gaps!==2*count)throw Error("defect");
 if(gaps===0){const [E,O]=strip(A),[EE,OO]=strip(mul(A,A));if(!eq(EE,mul(E,E))||!eq(OO,mul(O,O)))throw Error("composition");
 if(trace(A)!==trace(E)+trace(O)||trace(mul(A,J(n)))!==trace(E)-trace(O))throw Error("returns");}
 const B=mul(A,J(n)), decoded=mat(n,(i,j)=>A[i][j]);
 for(const X of [A,B]){
 const hi=[],lo=[];
 for(let i=0;i<n;i++)for(let j=i;j<n;j++){hi.push(X[i][j]);lo.push(X[j][i]);}
 let k=0;for(let i=0;i<n;i++)for(let j=i;j<n;j++){decoded[i][j]=hi[k];decoded[j][i]=lo[k++];}
 if(!eq(decoded,X))throw Error("seam chart");
 }
 binary++;
}
let finite=0;
for(const [n,q] of [[2,2],[2,4],[2,8],[3,2],[3,4],[3,8],[4,2],[4,4]]){
 const m=q>>1,p=n>>1,f=n&1,P=(i)=>n-1-i, spots=Array.from({length:n*n},(_,e)=>[Math.floor(e/n),e%n]).filter(([i,j])=>n*i+j<=n*P(i)+P(j));
 const hist=new Map(),keys=[];
 for(let x=0;x<q**spots.length;x++){
 const A=mat(n,()=>0);let y=x;for(const [i,j] of spots){const v=y%q;y=Math.floor(y/q);A[i][j]=A[P(i)][P(j)]=v;}
 const read=strip(A).map(T=>T.flat().map(a=>mod(a,q)).join(",")).join(";");
 hist.set(read,1+(hist.get(read)||0));if(read===strip(mat(n,()=>0)).map(T=>T.flat().join(",")).join(";"))keys.push(A);
 finite++;
 }
 for(const z of hist.values())if(z!==2**(p*p+f*p))throw Error("fiber");
 for(const A of keys)for(const B of keys)if(mul(A,B).flat().some(x=>x%q))throw Error("not square-zero");
}
console.log({binary,finite});
```
