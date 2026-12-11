# Integral homology of the 820-vertex ternary norm clique complex

Start from [Heraclitus's marked Cayley table and the two local cubes](https://github.com/eliottcassidy2000/math/commit/fa2792ff56e4fe3776bca7345347b052bd350723). The full flag complex \(X\) of that finite graph has
\[
H_0(X;\mathbb Z)=\mathbb Z,\quad
H_1(X;\mathbb Z)=\mathbb Z^{1440},\quad
H_2(X;\mathbb Z)=\mathbb Z^{1644},\quad
H_i(X;\mathbb Z)=0\ (i\ge3).
\]
There is no integral torsion. The cyclic action on \(H_2\) is two regular modules plus four trivial copies of \(\mathbb Z\). This is topology of the finite ternary norm chart, not a claim about the binary cubic graph or an absolute shtuka.

## Replace tetrahedral pieces by stars

The tetrahedra have two colors: the 1,845 line tetrahedra and the 1,640 independent tetrahedra. Within each color distinct tetrahedra intersect only at vertices. Every exotic edge is shared by one tetrahedron of each color. Every triangle belongs to precisely one tetrahedron: in every vertex link each edge is in exactly one local triangle (one triangle component and two cuboctahedra). Thus the two colored subcomplexes intersect in the exotic-edge graph, spanning all 820 vertices. There are \(820\cdot24/2=9,840\) exotic edges.

Replace each tetrahedron in a colored piece by the star joining its four vertices to its center. The replacement is a homotopy equivalence relative to the original vertices, since the star and tetrahedron are contractible CW complexes. Restricted to each common edge, the induced attaching map is homotopic relative endpoints to the two-edge path through its center. The original union is the homotopy pushout of the two colored subcomplexes along the exotic-edge graph (the inclusions are subcomplex inclusions). Use its double mapping cylinder, and collapse the vertical intervals at the original vertices. This gives a square complex \(Y\) homotopy equivalent to \(X\), with one square per exotic edge, joining its two paths through the two centers. See [Hatcher's mapping-cylinder discussion](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf).
The counts in \(Y\) are \(V=820+3485=4305\), \(E=4\cdot3485=13940\), \(F=9840\), so \(\chi=205\). The spread tetrahedra contribute stars but no square boundary rows. Also \(Y\) is connected since its paths realize the original graph edges.

## Integral cyclic block reduction

Let \(R=\mathbb Z[t,t^{-1}]/(t^{820}-1)\), with multiplication by \(t\) one translation. The exotic tetrahedra fall into four free translation orbits, two of each color. A first block of six square-orbits is paired with the two tetrahedron-orbits represented by
\[
A=\{0,1,10,91\},\qquad B=\{0,1,730,811\}.
\]
The second block is the image of the first under address multiplication by 3, with \(t\) replaced by \(t^3\). Each consists of six columns and eight star-port rows. The other rows are zero. The replay below checks the signed offsets against the local triangles.

Orient the ports consistently toward tetrahedron centers. Order the first block's six columns by exotic edge shifts \(1,9,10,81,90,91\). Multiplying individual columns by powers of \(t\) makes the four \(A\)-rows ordinary oriented edge incidence on a complete graph with four vertices; its ordered edges are \(01,12,02,23,13,03\). The three star edges at 0 give three unit pivots. On their kernel write the nonstar coefficients as \(x,y,z\) for \(12,23,13\). Then the coefficients on \(01,02,03\) are \(x+z,y-x,-y-z\), respectively. The four \(B\)-rows sum to zero; the first three on these cycle coordinates are
\[
M=\begin{pmatrix}
t^{10}-1 & 0 & t^{91}-1\\
1-t^9 & t^9-t^{90} & 1-t^{90}\\
0 & t^{90}-t^{100} & t^{90}-t^{91}
\end{pmatrix}.
\]
This is an integral change of rows and columns: the tree pivots have entries \(1\), and column rescalings are units. Work temporarily over \(\mathbb Z[t,t^{-1}]\). Every entry of \(M\) is divisible by \(t-1\). In \(M/(t-1)\), the bottom-right entry is \(-t^{90}\), a unit. Use it to clear its row and column. The first-column entries left in the two other rows are \(S_{10}\) and \(-S_9\), with \(S_j=1+t+\cdots+t^{j-1}\), because the pivot row has zero in that column. The identity \(S_{10}-tS_9=1\) gives a second unit pivot. Finally \(\det M=0\) identically: after extracting the factor \((t^{10}-1)t^{90}\), the remaining sum is
\[
(t^9-t^{90})(1-t)+(1-t^{90})(t^{10}-1)-(t^{91}-1)(1-t^9)=0.
\]
Thus the final entry after the two unit pivots of \(M/(t-1)\) is zero. Returning to \(M\), each first-block boundary reduces to three unit entries, two entries \(t-1\), and one zero column. In the second block the only change is \(t^3-1\) in place of \(t-1\). These operations survive passage to \(R\).

On the underlying integral lattice of \(R\), both \(t-1\) and \(t^3-1\) are oriented incidence maps of a single cycle, because both shift lengths are coprime to 820. Each has rank 819 and primitive image: its image is exactly the zero-sum lattice. Thus the square boundary has rank \(2(3\cdot820+2\cdot819)=8196\) and primitive image. Its kernel is two copies of \(R\) (one zero column per block) plus four cyclic-invariant constant vectors. This gives \(H_2\). The quotient by the square boundaries is torsion free, hence so is its subgroup \(H_1\); connectedness and the Euler characteristic give \(b_1=1+1644-205=1440\). This does not identify the fundamental group.

## Exact replay

The code uses the published Cayley table, constructs the translated tetrahedral orbits and each oriented square, then confirms the signed block table. Independent rank calculations on all 820 characters in \(\mathbb F_{821}\) give one rank 6 and 819 ranks 10. The Laurent reduction above is what proves integral primitivity, rather than inferring it from one finite-field check.

```js
(() => {
const n=820,S=[1,3,9,10,27,30,81,90,91,205,243,270,273,410,547,550,577,615,729,730,739,790,793,810,811,817,819],mod=x=>(x%n+n)%n;
const T=[[1,10,91],[1,730,811],[9,10,739],[9,90,819],[81,90,91],[81,810,811],[729,730,739],[729,810,819]];
const key=t=>t.slice().sort((a,b)=>a-b).join(",");
const tt=[...T,...T.map(t=>t.map(x=>x*3%n)),[205,410,615]].map((t,i)=>({t:[0,...t].sort((a,b)=>a-b),color:i===16?2:Number(![0,3,5,6].includes(i%8))}));
const rep=[],wMap=new Map();
for(const {t,color} of tt) {
 const a=key(t);if(wMap.has(a)){if(rep[wMap.get(a)[0]].color!==color)throw Error("color");continue;}
 const j=rep.length;rep.push({t,color});
 for(let g=0;g<n;g++){
  const k=key(t.map(x=>mod(x+g)));if(!wMap.has(k))wMap.set(k,[j,g]);
 }
}
const rows=rep.flatMap(({t,color},i)=>color===2?[]:t.map((a,j)=>[i,j]));
const edges=S.filter(a=>a<410&&a!==205);
const terms=edges.map(a=>{
 const pair=tt.filter(({t})=>t.includes(a)).sort((x,y)=>x.color-y.color);
 if(pair.length!==2||pair[0].color!==0||pair[1].color!==1)throw Error("edge star");
 return pair.flatMap(({t},j)=>{
  const [i,b]=wMap.get(key(t)),r=rep[i].t;
  return [0,a].map((v,h)=>[rows.findIndex(([k,o])=>k===i&&r[o]===mod(v-b)),b,((-1)**(j+h))]);
 });
});
const p=821,A=3;
const powers=Array(n).fill(1);for(let i=1;i<n;i++)powers[i]=powers[i-1]*A%p;
if(new Set(powers).size!==n)throw Error("root");
const rank=M=>{let i=0;for(let j=0;j<M[0].length;j++){
 const k=M.findIndex((row,k)=>k>=i&&row[j]%p);if(k<0)continue;
 [M[i],M[k]]=[M[k],M[i]];let inv=1;while(M[i][j]*inv%p!==1)inv++;
 for(let k=i+1;k<M.length;k++)if(M[k][j]){const z=M[k][j]*inv%p;for(let a=j;a<M[k].length;a++)M[k][a]=(M[k][a]-z*M[i][a]+p*p)%p;}
 i++;
 }return i;};
const order=i=>{let a=n,b=i;while(b)[a,b]=[b,a%b];return n/a;};
const hist={}, low={};let total=0;
for(let j=0;j<n;j++){
 const M=Array.from({length:rows.length},()=>Array(terms.length).fill(0));
 terms.forEach((q,c)=>q.forEach(([r,t,s])=>{if(r<0)throw Error("port");M[r][c]=(M[r][c]+s*powers[t*j%n]+p)%p;}));
 const u=rank(M);total+=u;hist[u]=(hist[u]??0)+1;const h=order(j)+":"+u;low[h]=(low[h]??0)+1;
}
const first=[0,2,3,6,7,8];
const want=[[0,0,1,1,0,-1,4,0,-1,5,0,1],[1,819,1,2,819,-1,7,9,-1,4,9,1],[0,0,1,2,0,-1,7,9,-1,5,9,1],[2,810,1,3,810,-1,6,90,-1,7,90,1],[1,819,1,3,819,-1,6,90,-1,4,90,1],[0,0,1,3,0,-1,6,90,-1,5,90,1]];
if(JSON.stringify(first.map(i=>terms[i].flat()))!==JSON.stringify(want))throw Error("signed first block");
const norm=q=>q.map(r=>r.join(",")).sort().join(";");
for(const i of first){const j=edges.indexOf(edges[i]*3%n);if(j<0||norm(terms[j])!==norm(terms[i].map(([r,b,s])=>[r+8,3*b%n,s])))throw Error("Frobenius block");}
if(hist[6]!==1||hist[10]!==819||total!==8196)throw Error("Fourier replay");
return {hist,total,betti:[1,9840-204-total,9840-total]};
})()
```

## Three archive bridges

- [Pfaffian-path overlap decomposition](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918) separates edges from triple coincidences; here no triangle is shared across the two kinds of tetrahedron, leaving exactly squares in the gluing.
- [Cayley coordinates of odd numbers](https://github.com/eliottcassidy2000/math/commit/a7e0c81b040253cb5546b0a0b27aec9bff107571) suggested keeping cyclic addresses as coefficients rather than counting unlabeled tetrahedra. The two incidence blocks are genuinely marked Frobenius mates.
- [Winding a capped strip](https://github.com/eliottcassidy2000/math/commit/bc724afcf64c39bbd25129ad301ad1295fe83928) shows that local torsion-free panels need not glue torsion-freely. Here it is the zero-sum image of the two cyclic difference operators, not the local cuboctahedral graph, that rules out torsion.

The higher binary norm pencil and binary cubic Singer spectrum give related but distinct translation structures. Neither their strong expansion nor the Smith indistinguishability of the quadric read rings determines this ternary homology.
