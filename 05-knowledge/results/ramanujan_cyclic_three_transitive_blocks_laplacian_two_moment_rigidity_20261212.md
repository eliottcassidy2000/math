# The weighted triangle loses a norm coordinate; the fourth moment restores it

**PROVED.** In a directed triangle with three nonempty transitive blocks of sizes a,b,c, the full outgoing Laplacian determines the unordered size triple, even when all eigenvalues are integers. In fact the centered second and fourth moments suffice. For three distinct sizes exactly two ordinary tournaments share that spectrum: a converse pair. The positive imaginary heights alone fail even after identifying converses, first at order nine in this family. This tests the unequal-child boundary of the [equal-word imaginary decoder](ramanujan_triangle_tetrahedron_imaginary_laplacian_address_20261212.md).

## 1. Exact spectrum and what the imaginary read keeps

Put N=a+b+c, s=ab+bc+ca, and p=abc. Order the three blocks cyclically. The constant-block quotient is the weighted outgoing Laplacian

    [ b −b  0 ]
    [ 0  c −c ]
    [−a  0  a ].

Its polynomial is t(t²−Nt+s). On the complementary *quotient by* the block constants, a block of size a has the nonzero eigenvalues 1,…,a−1 of its transitive Laplacian shifted by b, and similarly around the cycle. This follows by ordering the vertices of the block transitively: its Laplacian is triangular. The full spectrum thus consists of zero, the two quadratic roots, and the three integer intervals with multiplicity

    [b+1,N−c−1],  [c+1,N−a−1],  [a+1,N−b−1].

Empty intervals contribute nothing. The multiplicity generating polynomial of these intervals, multiplied by 1−z, is Σ_(v=a,b,c)(z^(v+1)−z^(N−v)). Hence the full spectrum is symmetric in the size list, not just cyclically invariant. It is unchanged if one reverses the macro triangle. It is also symmetric about N/2 once the zero eigenvalue is removed.

For x=b−a, y=c−b, the squared positive height, when it exists, is

    s−N²/4 = (N²−4(x²+xy+y²))/12.

Thus the height reads one Eisenstein norm, not the individual legs x,y. For every m≥3 the two unordered triples (m−2,m+1,m+1) and (m−1,m−1,m+2) have the same positive height: they reflect through the mean m but are not reorderings. At N=9 they are (1,4,4) and (2,2,5), with height √15/2; exact enumeration of sorted triples through order nine finds no earlier positive-height collision between different size multisets. Even the empty height list first aliases two different triples at nine: (1,1,7) and (1,2,6). Sizes of maximal modules distinguish each of these pairs, even if converse is allowed.

## 2. Two even moments recover the lost symmetric coordinates

For j=2,4 let M_j be the sum of (λ−N/2)^j over nonzero eigenvalues, and let B_j be the sum of (k−N/2)^j for k=1,…,N−1 (the corresponding transitive reference). Then

    M₂ = B₂ − 2p,
    M₄ = B₄ + p(2s − N² + 2N − 2).

The first identity recovers the number p of cyclic triangles in the whole tournament. The fourth then uniquely recovers s because p>0. Thus the three sizes are precisely the positive integral roots of u³−Nu²+su−p.

**Derivation.** Multiplicity differences at the integer interval starts and ends allow the three centered real interval contributions to be written as Σ_(v=a,b,c) F_j(N/2−v), where the polynomial F_j(r) sums the jth powers of −r+1,…,r−1, interpreted as the signed sum when r≤0. This follows either by generating polynomials or telescoping: F_j(r+1)−F_j(r)=r^j+(-r)^j, with F_j(0)=F_j(1/2)=0 for j>0. Explicitly,

    F₂(r) = 2r³/3 − r² + r/3,
    F₄(r) = 2r⁵/5 − r⁴ + 2r³/3 − r/15.

The quadratic roots contribute 2(N²/4−s)^(j/2), including a repeated or complex pair; B_j=F_j(N/2). Expanding with the power sums of a,b,c gives the two displayed formulas. In detail the sums of squares through fifth powers are N²−2s, N³−3Ns+3p, N⁴−4N²s+2s²+4Np, and N⁵−5N³s+5Ns²+5N²p−5sp. No root separation or diagonalizability is needed.

## 3. Exactly what ordinary information remains missing

A proper module cannot meet two blocks and miss the third: a vertex in the third sees the two contacts oppositely. If it meets all three but omits a vertex, that omitted vertex sees the two other blocks oppositely. The three blocks are therefore exactly the maximal proper modules. Every isomorphism on the quotient is a rotation, so a cyclic order of sizes is determined up to rotation by the ordinary tournament. With a repeated size the two possible directions are isomorphic, and with distinct sizes they are not. The Laplacian therefore classifies this entire family **up to converse**, and fails for ordinary A000568 already at sizes (1,2,3). A single comparison between two different-sized blocks restores the direction when all sizes differ. Nothing here reconstructs a general tournament or its Hamilton-line incidences.

The concrete archive transfer is [October S68’s canonical composition tree](session68_tournament_composition_classification_20261026/README.md). Its linked primary paper [Boussaïri–Chergui–Ille–Zaidi, Prop. 44 and §4](https://arxiv.org/html/1805.04607v1#S4) distinguishes passage into a strong module from recognition in the cyclic-triple hypergraph. The direct argument above uses actual tournament modules; it does not assume that generic hypergraph modules are tournament modules. The equal 3/4 tower and the present heterogeneous triangle use the same block-constant construction; the eigenvalues here expose a norm-shaped collapse, while an independent fourth moment supplies the missing symmetric coordinate. This is a typed instance of the archived [sum/mixed-product/power and retained scale chart](f_g_tournament_platonic_three_to_five_20261208.md), not a new definition of either f or g.

**Next test.** Replace the three transitive blocks by recursive children. The same weighted quotient survives but its two roots need not be distinguishable from child heights. Ask whether low even moments and the cyclic-triangle count separate the first genuinely heterogeneous recursive aliases, or whether nonconverse full cospectrality then appears.

### Exact replay

Constructs each directed graph and computes the second and fourth traces of 2L−NI over integers (remove the zero eigenvalue contribution explicitly). All 406 sorted positive triples of orders through 24 satisfy the two identities; the imaginary read lands on its two first collisions at nine.

```js
function mat(a,b,c){
 const n=a+b+c,g=Array.from({length:n},(_,i)=>i<a?0:i<a+b?1:2);
 const L=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&(g[i]===g[j]?i<j:(g[j]-g[i]+3)%3===1)){
  L[i][i]+=2n;L[i][j]=-2n;
 }
 for(let i=0;i<n;i++)L[i][i]-=BigInt(n);
 return L;
}
function traces(A){
 const n=A.length, B=Array.from({length:n},()=>Array(n).fill(0n));let t2=0n,t4=0n;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)B[i][j]+=A[i][k]*A[k][j];
 for(let i=0;i<n;i++){t2+=B[i][i];for(let j=0;j<n;j++)t4+=B[i][j]*B[j][i];}return [t2,t4];
}
let checks=0, first=null,firstPositive=null;
for(let n=3;n<=24;n++){
 const m=new Map(),f=[];
 for(let k=1;k<n;k++)f.push(BigInt(2*k-n));
 const B2=f.reduce((u,v)=>u+v**2n,0n), B4=f.reduce((u,v)=>u+v**4n,0n);
 for(let a=1;3*a<=n;a++)for(let b=a;2*b<=n-a;b++){
  const c=n-a-b,p=BigInt(a*b*c),s=BigInt(a*b+b*c+c*a);
  const [u,v]=traces(mat(a,b,c));
  if(u-BigInt(n)**2n!==B2-8n*p||v-BigInt(n)**4n!==B4+16n*p*(2n*s-BigInt(n*n-2*n+2)))throw Error("moments");
  const q=4*Number(s)-n*n,h=Math.max(0,q);
  if(m.has(h)&&!first)first=[n,h,m.get(h),[a,b,c]];
  if(h>0&&m.has(h)&&!firstPositive)firstPositive=[n,h,m.get(h),[a,b,c]];
  m.set(h,[a,b,c]);checks++;
 }
}
console.log({checks,first,firstPositive});
```
