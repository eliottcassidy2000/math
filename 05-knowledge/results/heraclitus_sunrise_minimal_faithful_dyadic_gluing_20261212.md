# Smallest faithful integral gluing for the dyadic signed square

[Hadamard's two stable lattices](https://github.com/eliottcassidy2000/math/commit/bdc6a0a5e32e0af5d82763608cd7c83c8be7afc1) give jointly nonfaithful first-digit actions of the intrinsic dyadic order. The [two hidden bits relay](https://github.com/eliottcassidy2000/math/commit/129900f1740f5bfb219f07ad273ff143dbba6f0e) repairs the readout. Here we instead change the module, retaining ordinary matrix composition and no extra scalar marks.

Let \(R=\mathbb Z_2[I,A,B,AB]\) for
\[
 A=\begin{pmatrix}0&-2\\1&0\end{pmatrix},\qquad B=\begin{pmatrix}1&2\\1&-1\end{pmatrix}.
\]
Put \(M=L_0\oplus L_1\) for the two stable lattices, with ordered bases \((e_1,e_2)\) and \((2e_1,e_2)\). Among full \(R\)-stable sublattices \(S\subseteq M\), the least index for which \(S/2S\) is faithful over \(R/2R\) is **four**. Exactly **two** sublattices at that index work. In the original bases they are the two pullbacks of the graphs
\[
 \bar v_1=J\bar v_0,\qquad \bar v_1=J(1+N)\bar v_0,\qquad
 N=\begin{pmatrix}0&0\\1&0\end{pmatrix},
\]
where \(J\) is the coordinate swap. Both are isomorphic to the left regular \(R\)-module. Thus either gluing gives faithful intrinsic readout at **all** precisions through the single action on \(S/2^kS\).

## Why index two is insufficient

Write \(x=\bar A\), \(y=\overline{B-1}\). The algebra modulo 2 is \(\mathbb F_2[x,y]/(x^2,y^2)\). Every nonzero ideal contains \(xy\): for an element without constant term multiply by \(x\) or \(y\) to retain only a nonzero top term, unless it already is \(xy\); an element with nonzero constant term is a unit. A reduced module is therefore faithful iff \(xy\) acts nontrivially.

The integral lift \(D=A(B-1)\) of \(xy\) sends \(M\) into \(2M\). Use \(J\) to identify the second residue space's labels with the first. Then \(A,B-1\) both reduce to \(N\oplus N\), while \(D/2\) reduces to \(I\oplus(I+N)\). These follow by direct multiplication: in the first basis \(D/2=[[-1,2],[0,1]]\), in the second \([[-1,1],[0,1]]\). The lift \(D\) acts by zero on \(S/2S\) exactly when \(D/2\) preserves \(S\).

Index one thus fails. For an index-two stable lattice the corresponding residue hyperplane contains the image of \(N\oplus N\), since the induced nilpotent on its one-dimensional quotient is zero. Hence the hyperplane is preserved by \(I\oplus(I+N)\), which differs from identity by a map landing in that image. This also fails.

## Exhausting index four

The quotient cannot be cyclic of order four: an endomorphism induced by \(A\) on such a quotient would be multiplication by a scalar with square \(-2\bmod4\), which does not exist. Thus \(S\) contains \(2M\), and corresponds to an \(N\oplus N\)-stable plane \(W\) in \(M/2M\).

Write the two leading coordinates as \(t\in\mathbb F_2^2\) and the two lower coordinates as \(b\in\mathbb F_2^2\), so \(N\oplus N\) maps \((t,b)\mapsto(0,t)\). A plane supported in the lower space is preserved by \(D/2\). A plane cannot project with rank two to the leading space, since its image under the nilpotent would already fill the lower space. In the rank-one case let \(\tau=(\tau_0,\tau_1)\ne0\) generate the leading image. Then \(W\) has a basis \((\tau,b),(0,\tau)\), with \(b\) taken modulo \(\tau\). The extra contribution of \(D/2-I\) to the first basis vector is \((0,(0,\tau_1))\). It is outside \(W\) exactly when \(\tau=(1,1)\). The two choices of \(b\) modulo \(\tau\) give exactly the two graph pullbacks above. This is both a classification and a lower bound, not just the cost of one proposed design.

For the first graph take the vector \((e_1,e_2)\) in \(M\), for the second take \((e_1,2e_1+e_2)\). Evaluation on either ordered pair identifies the intersection order \(\mathcal I=\operatorname{End}(L_0)\cap\operatorname{End}(L_1)\) with \(M\) as an additive lattice: reading the first coordinate determines the first column, then subtracting twice that column when needed gives the second. Restricting to \(R\) gives an \(R\)-linear injection into the indicated \(S\), since the vector lies in \(S\) and \(S\) is stable. Its image has index \([\mathcal I:R]=4\), so is all of \(S\). This proves the integral regular representation assertion and the all-depth consequence.

The phenomenon is a submodule gluing, not a section of the visible algebra, nor an enlargement of the marked order. It concerns the auxiliary rank-four module, not the integral endomorphism ring of the four elliptic curves.

## Archive and replay

A timestamp-indexed draw from the older linked-lattice hits gave [S215's lonely-runner sampling audit](https://github.com/eliottcassidy2000/math/commit/45ed1ca5fd8324ebcdd4b3a31d69c9192aad8252). Its useful distinction is that an underlying lattice can be retained while the sampled statistic changes. Here the ambient pair of lattices stays fixed, and changing only the permitted paired vectors recovers an invisible direction. No lonely-runner estimate is imported.

The replay scans every plane and hyperplane in the four-dimensional residue space using the literal two local matrices, plus the whole space. Among 35 planes, 7 are stable and 2 faithful. Among 15 hyperplanes, 3 are stable and none faithful. The cyclic index-four possibility is excluded by the congruence proof above.

```js
const A0=[[0,-2],[1,0]], A1=[[0,-1],[2,0]];
const B0=[[1,2],[1,-1]], B1=[[1,1],[2,-1]];
const AB=(a,b)=>a.map((r,i)=>b[0].map((_,j)=>r[0]*b[0][j]+r[1]*b[1][j]));
const Q=(a,b)=>AB(a,b.map((r,i)=>r.map((v,j)=>v-+(i===j)))).map(r=>r.map(v=>v/2));
function act(m0,m1,z){
 let v=Array.from({length:4},(_,i)=>(z>>i)&1);
 return [m0,m1].flatMap((m,k)=>m.map(r=>(r[0]*v[2*k]+r[1]*v[2*k+1])&1))
        .reduce((s,v,i)=>s+(v<<i),0);
}
let table={};
for(const size of [4,8,16]){
 let total=0,stable=0,good=[];
 for(let m=1;m<65536;m+=2){
  let W=Array.from({length:16},(_,i)=>i).filter(i=>(m>>i)&1);
  if(W.length!==size||W.some(a=>W.some(b=>!((m>>(a^b))&1))))continue;
  total++;
  if(W.some(v=>!W.includes(act(A0,A1,v))||!W.includes(act(B0,B1,v))))continue;
  stable++;
  if(W.some(v=>!W.includes(act(Q(A0,B0),Q(A1,B1),v))))good.push(W);
 }
 table[size]={total,stable,good};
}
if(table[4].good.length!==2||table[8].good.length||table[16].good.length)throw Error("faithfulness");
console.log(table);
```
