# Polynomial motif delay with the full vertex-marked walk series fixed

**PROVED with FINITE-EXACT checks.** There are explicitly matched pairs of strong tournaments on \(N_j=12\cdot 11^j\) vertices with the same outdegree at every matched label and the same counts of open and closed walks with every prescribed vector of labeled vertex visit multiplicities. Yet their induced tournament counts agree only through order \(7\cdot5^j-1\): an explicit motif at order \(7\cdot5^j\) has count difference of absolute value one. For \(j\ge1\) this first detector is already strongly connected. The five-slot version gives \(12\cdot5^j\) vertices and first detector \(8\cdot2^j-1\), again strong for \(j\ge1\).

The order of operations matters. The [Paley amplifier followed by a seam wrapper](shannon_paley11_five_mark_polynomial_delay_20261211.md) obtains self-converse pairs on \(36\cdot 11^j\) vertices with matching pointwise path and cycle data and separate ordinary/strong thresholds. Here the seam comes **before** the amplifier and supplies interchangeable one-port responses. We do not assert self-converseness or invariance of the thresholds after merging motifs with their converses.

## What is preserved at a rank-one interface

For an adjacency matrix \(A\), assign an independent diagonal variable to each vertex, collected in \(D\), and keep both \(p_A=\det(D-A)\) and \(g_A=\mathbf1^{\mathsf T}(D-A)^{-1}\mathbf1\). In a substitution, each cross-child block is either zero or an all-ones rectangle. If \(A_i\) are the children, \(S\) the skeleton adjacency matrix, \(H=\operatorname{diag}(g_{A_i})\), the elementary determinant lemma and block inversion give
\[
 p_A=\left(\prod_i p_{A_i}\right)\det(I-SH),
 \qquad
 g_A=\mathbf1^{\mathsf T}(H^{-1}-S)^{-1}\mathbf1 .
\]
To see the reduction, insert the child indicator vectors as columns of \(U\). The full cross-child part is \(USU^{\mathsf T}\), and \(U^{\mathsf T}(D-\bigoplus_i A_i)^{-1}U=H\). These identities are in the rational function field of the diagonal variables; no evaluation at a singular matrix is needed. Replacing \(S\) by \(S^{\mathsf T}\) leaves both expressions unchanged: for the determinant use transposition and \(\det(I-HS)=\det(I-SH)\); for the scalar use transposition of the reduced inverse. More generally any **fixed** wrapper treats children with the same \(p,g\) as interchangeable, even with every vertex independently marked.

Put \(Z=D^{-1}\) and expand formally at \(Z=0\). The series \(g_A=\mathbf1^{\mathsf T}(I-ZA)^{-1}Z\mathbf1\) marks every vertex of an open walk, endpoints included. Also
\[
 -\log\det(I-ZA)=\sum_{\ell\ge1}\operatorname{tr}((ZA)^\ell)/\ell
\]
marks rooted closed walks (one visit per step) after multiplying the homogeneous degree-\(\ell\) part by \(\ell\). Consequently \(p,g\) retain visit multiplicities, including repeated visits and labels, but do not retain encounter order or the two ordered endpoints. Extracting squarefree monomials recovers paths on each fixed label set and, by products with separate length variables, counts of ordered path covers. The principal adjacency minors are coefficients of \(p_A\). Since outdegrees agree at each label in our construction, the same statement holds for out-Laplacian principal minors, by changing the diagonal variables.

The earlier [Heisenberg compiler for tournament substitutions](session192_surprising_approaches_20261105/symplectic_substitution/verify.py) uses a scale margin to preserve **each cross-child arc** in a separate geometric encoding. The present map deliberately loses more: it uses only the child's one-port pair \(p,g\), and ignores cross-child order at an unmarked port. An ordered source and receiver in different children can still detect a reversed arc in one step. Nor does rank two obey the same scalar reduction: for a cyclic three-child skeleton with two corresponding ports, transfer matrices \(I+E_{12}\), \(I+E_{21}\), and \(\operatorname{diag}(1,2)\) give traces 4 and 5 in the two product orders. The reversal changes the reduced determinant. This is a weighted interface counterexample, not an unweighted tournament construction.

## The seed and the amplifier

Use three four-vertex children around a directed triangle: a transitive four, a source above a cyclic triangle, and the strongly connected four in the replay. Reverse just the outer triangle to obtain the second board. The labeled outdegrees stay fixed, and the preceding formula fixes \(p,g\). The child cyclic-triangle counts are \((0,1,2)\), and strong-four counts are \((0,0,1)\).

Here is the small induced-deck check in algebraic form. For two occupied children, the signed change of a specified ordered pair of motifs is the determinant of the two child-count vectors with the constant vector. For three occupied children, it is the determinant of the three count vectors, by expanding the two cyclic orientations. At sizes at most six any two-child split either has a factor of size at most two, whose count vector is constant, or is \(3+3\), whose triangle count vectors are in the span of the constant and cyclic-triangle vectors. Any three-child split at those sizes has two constant vectors. At size seven the directed join of a cyclic triangle to a strong four has a unique split across two occupied children along its two strong components; a three-child occupancy would itself be strong. Thus its gap is
\(\left|\det(\mathbf1,(0,1,2),(0,0,1))\right|=1\).

Now use the [eleven-slot Paley marks](shannon_paley11_five_mark_polynomial_delay_20261211.md): in the fixed Paley tournament on \(\mathbb Z/11\), insert the second board into slots \(S=\{0,1,2,3,6\}\) or \(T=\{0,2,3,4,6\}\), and the first into the others. Repeat on the resulting pair. All labels are matched by slot and then within the matched child. The fixed regular skeleton adds the same degree at each label, and the equal \(p,g\) can be substituted at any slot without changing the wrapper response.

For completeness the amplification does not require the starting directed detector \(F\) to be strong. Write each marked factor as the first child's deck plus its difference with the other child. Terms with fewer than five difference factors cancel by the marked orbit decks: the four-subset orbit multisets coincide, as do the smaller decks by double counting. If the first child difference is at size \(d\), five difference factors cannot contribute below \(5d\). Let \(K\) be the Paley subtournament on \(S\); it is strong and has no nontrivial proper module. The target \(K[F,F,F,F,F]\) is strong regardless of the internal connectivity of \(F\). Its maximal proper modules are the five displayed blocks: a module meeting multiple blocks either projects to a forbidden proper module of the skeleton, or meets all blocks and cannot omit any vertex because the skeleton is strong. A five-factor choice at size \(5d\) has all five blocks of size \(d\), so it must use these modules; the nonisomorphic skeleton on \(T\) cannot contribute. Thus the count gap is the fifth power of the previous gap in absolute value, and the size multiplies by five. This proves the claimed family. Substituting the [pentagon side/diagonal amplifier](riemann_tournament_pentagon_amplifier_first_motif_20261211.md) instead gives the stated \(2d+1\) recurrence from the same seed; its strong target is a cyclic triangle of two copies of \(F\) and a singleton.

**Scope.** This is a finite tournament construction. Vertex weights and correspondence are fixed as described, not an unlabeled reconstruction theorem; the weight marks commute and do not record open-walk endpoints. There is no implication for the two-transitive-wing encoder or for the behavior of Rule 30. A sharp next test is to ask which additional noncommuting endpoint reads recover the first induced detector, instead of assuming a stronger scalar spectrum will do it.

## Exact replay

Node.js. This checks the seed's directed decks through size seven, 24 independent diagonal determinant and scalar-transfer evaluations on induced subsets of the seed and first pentagon pair, the finite Paley orbit/prime-module data, and two weighted induced evaluations on the order-132 Paley pair. The recurrence, not numerical testing, gives the all-level statement.

```js
const n=12, Tr=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i<j)));
const U=[[0,1,1,1],[0,0,1,0],[0,0,0,1],[0,1,0,0]], S=[[0,1,1,0],[0,0,1,1],[0,0,0,1],[1,0,0,0]];
const adj=(L,C)=>{const m=L[0].length;return Array.from({length:L.length*m},(_,i)=>Array.from({length:L.length*m},(_,j)=>{const a=Math.floor(i/m),b=Math.floor(j/m);return a===b?L[a][i%m][j%m]:+C(a,b);}));};
const X=adj([Tr,U,S],(a,b)=>(b-a+3)%3===1),Y=adj([Tr,U,S],(a,b)=>(a-b+3)%3===1);
const G=adj([Y,Y,X,X,X],(a,b)=>[1,2].includes((b-a+5)%5)),H=adj([Y,X,Y,X,X],(a,b)=>[1,2].includes((b-a+5)%5));
function bare(A){A=A.map(a=>a.map(BigInt));let q=1n,s=1n;for(let i=0;i<A.length-1;i++){if(!A[i][i]){let j=i+1;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;[A[i],A[j]]=[A[j],A[i]];s=-s;}
 for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++)A[j][k]=(A[i][i]*A[j][k]-A[j][i]*A[i][k])/q;q=A[i][i];}
 return s*A.at(-1).at(-1);}
const dmat=(A,d,c)=>A.map((x,i)=>x.map((y,j)=>(i===j?d[i]:0)-y+c));
let tests=0;for(const [A,B] of [[X,Y],[G,H]])for(let r=0;r<6;r++){const n=A.length,S=Array.from({length:n},(_,i)=>i).filter(i=>(i*13+r*17)%23>r);
 const u=S.map(i=>S.map(j=>A[i][j])),v=S.map(i=>S.map(j=>B[i][j])),d=S.map(i=>n+1+(i*i*57+r*101)%61);
 for(const c of [0,1]){if(bare(dmat(u,d,c))!==bare(dmat(v,d,c)))throw [n,r,c];tests++;}}
function can(A,S){const n=S.length,L=Array.from({length:n},()=>[]);for(const i of S)L[S.reduce((z,j)=>z+A[i][j],0)].push(i);const B=L.flatMap((x,j)=>x.map(()=>j)),seen=new Set(),R=[];let val=Infinity;
 function f(j,w){if(j===n){val=Math.min(val,w);return;}for(const q of L[B[j]])if(!seen.has(q)){let t=w;for(const p of R)t=2*t+A[p][q];R.push(q);seen.add(q);f(j+1,t);seen.delete(q);R.pop();}}
 f(0,0);return val;}
function deck(A,k){const C=new Map(),S=[];function f(i){if(S.length===k){const x=can(A,S);C.set(x,(C.get(x)??0)+1);return;}for(let j=i;j<=A.length-k+S.length;j++){S.push(j);f(j+1);S.pop();}}f(0);return C;}
const status=[];for(let k=1;k<=7;k++){const A=deck(X,k),B=deck(Y,k);const r=[...new Set([...A.keys(),...B.keys()])].filter(x=>(A.get(x)??0)!==(B.get(x)??0));if(k<=6&&r.length||k===7&&!r.length)throw k;status.push(r.length);}
const f=can(Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>i<3&&j<3?+((j-i+3)%3===1):i>=3&&j>=3?S[i-3][j-3]:+(i<3))), Array.from({length:7},(_,i)=>i));const a=deck(X,7),b=deck(Y,7);
console.log({tests,status,gap:(a.get(f)??0)-(b.get(f)??0)});

const marks0=new Set([0,1,2,3,6]), marks1=new Set([0,2,3,4,6]);
const V=Array.from({length:11},(_,i)=>i), Q11=[1,3,4,5,9], pal=(a,b)=>Q11.includes((b-a+11)%11);
const list=m=>V.filter(i=>m>>i&1), mask=S=>[...S].reduce((q,i)=>q|1<<i,0);
const orb=m=>Math.min(...Q11.flatMap(a=>V.map(b=>mask(list(m).map(i=>(a*i+b)%11)))));
const delete1=m=>list(m).map(i=>orb(m^(1<<i))).sort((a,b)=>a-b).join();
const m0=mask(marks0),m1=mask(marks1);
if(delete1(m0)!=="15,23,29,39,43"||delete1(m1)!==delete1(m0))throw Error("Paley deck");
const sk=m=>list(m).map(i=>list(m).map(j=>+pal(i,j)));
const K=sk(m0),J=sk(m1), I=[0,1,2,3,4];
if(can(K,I)===can(J,I))throw Error("Paley isomorphism");
for(let m=1;m<31;m++){const B=I.filter(i=>m>>i&1);
 if(B.length>1&&I.every(i=>m>>i&1||B.every(j=>K[i][j]===K[i][B[0]])))throw Error("Paley module");
 if(!I.some(i=>(m>>i&1)&&I.some(j=>!(m>>j&1)&&K[i][j])))throw Error("Paley nonstrong");}
const PA=adj(V.map(i=>marks0.has(i)?Y:X),pal),PB=adj(V.map(i=>marks1.has(i)?Y:X),pal);
const chosen=Array.from({length:132},(_,i)=>i).filter(i=>i%3!==1);
const aa=chosen.map(i=>chosen.map(j=>PA[i][j])),bb=chosen.map(i=>chosen.map(j=>PB[i][j]));
const dd=chosen.map(i=>153+(i*i+59*i)%137);
for(const c of [0,1])if(bare(dmat(aa,dd,c))!==bare(dmat(bb,dd,c)))throw Error("Paley response");
console.log("Paley finite orbit, prime module, and 2 weighted induced checks passed.");
```
