# Crossed tournament tilings: from a shared diagonal to matching gauges

**Proved, marked charts.** The two proposed staircase sizes are exact. A perpendicular cut is a change of coordinates if both instruments are re-registered, and a genuine twist if just the middle matching changes. Following that distinction gives an integral theorem: two banks of matching seams have a saturated linear contrast lattice, but a third bank can create torsion of any prescribed prime characteristic. The graph behind two banks is an incidence graph; for three linear banks the missing invariant is an additive character.

## 1. Two triangular disks and their boundary

In the [project's formal tile coordinates](https://github.com/eliottcassidy2000/math/blob/9f2e2a65a845b4f37398a456efb8c7ad165fa39b/04-computation/lean/TournamentH7/TournamentH7/StaircaseTileModel.lean#L40-L69), a size-\(N\) staircase tile is \((h,l)\) with \(0\le l<h<N\) and \(h-l\ge2\). Using ports \(0,\ldots,n-1\):

| Matrix chart | First tiling | Second tiling | Gluing rule |
|---|---|---|---|
| strict, size \(n+1\) | cell \((h-1,l)\) | cell \((l,h-1)\) | no shared cells, diagonal declared zero |
| weak, size \(n+2\) | cell \((h-2,l)\) | cell \((l,h-2)\) | agree on the \(n\) tiles \(h=l+2\) |

These maps have explicit inverses by adding 1 or 2 to the larger port. The weak chart is a fiber product over the \(n\) diagonal entries, not a pair of independently chosen tilings: it has \(2^{n^2}\) binary states. Geometrically the weak triangles share a diagonal strip of entries. Reflect the column order to put that strip on \(i+j=n-1\). Thus \(A\mapsto AJ\), with \(J\) the reversal permutation, gives the anti-diagonal chart and identifies the shared entries with \(\operatorname{diag}(AJ)\). The strict anti-diagonal version sets these entries to zero rather than setting \(\operatorname{diag}(A)\) to zero. Keeping both strips on the same board gives \(2n-\mathbf 1_{n\text{ odd}}\) boundary coordinates. No tournament isomorphism quotient is taken. This separates the perpendicular cut from the project's older [two mirrors](https://github.com/eliottcassidy2000/math/blob/9f2e2a65a845b4f37398a456efb8c7ad165fa39b/07-reflections/the-parity-skeleton-and-the-two-mirrors.md): permuting the measurement coordinates need not be bit complement or the reflection internal to one staircase.

## 2. Multiplication is gluing directed paths

A matrix is a weighted directed graph between a row copy and a column copy of the port set. Compose two such graphs by identifying the first one's terminal ports with the second one's initial ports along a permutation \(P\). The weight of the resulting two-edge paths between given endpoints is the corresponding entry of \(APB\). It counts paths over the integers, records parity over \(\mathbb F_2\), and tests existence over the Boolean semiring. Multiple gluing stages compose associatively if the product diagonal is not prematurely discarded.

A coherent change of shared coordinates replaces \(A,B\) by \(AP^{-1},PB\), which cancels. An uncompensated reversal replaces \(AB\) by \(AJB\), which need not even preserve rank. In dimension three, in one-based matrix units, \(E_{21}E_{13}=E_{23}\) but \(E_{21}JE_{13}=0\), even with strict inputs and strict output. At fixed reversal the product \(A\star B=AJB\) is associative with identity \(J\); \(A\mapsto AJ\) identifies it with ordinary multiplication. The new information is the matching **relative to another retained chart**, not a new matrix algebra in a single chart.

## 3. Two families of seams: a graph theorem over the integers

Let each of two banks partition the \(n^2\) cells into \(n\) permutation matrices. Form the bipartite multigraph whose left and right vertices are the matchings from the two banks. Each cell gives an edge connecting the two matchings using it. Let \(c\) be the number of connected components. A combination of bank matrices at a cell is the sum of coefficients at that edge's endpoints; negate the right coefficients and this is an oriented incidence gradient.

The span has rank \(2n-c\), with exactly one redundant matching per connected component. It is saturated in the raw cell lattice: for any integer array in its rational span, choose a root in each component and recover integer potentials by integrating its integer differences on a spanning tree. The other edges agree because the given array already has zero circulation around every cycle. Equivalently, those cycle circulations are the exact obstruction to representing an arbitrary edge array by a bank sum. Dropping a single matching per component gives an integral basis of the span, since one root potential may be set to zero independently in each component.

For seam *differences* subtract a fixed retained matching. The result is precisely the zero row-sum part of that span (every row sum of a combination is the sum of all its matching coefficients), and hence again saturated; the basis differences have rank \(2n-c-1\). This controls every later marked contraction \(X\mapsto AXB\). It is a universal sharp bound: invertible operands, for instance strict derangement matrices at \(n\ge2\), preserve all these directions before projecting the output. A particular \(A,B\) or a strict output projection can lose additional directions.

For the perpendicular chart on cyclically labeled ports, translate both seam directions around the square: \(i-j=s\) and \(i+j=t\) modulo \(n\). The latter includes the anti-diagonal at \(t=n-1\). The graph of possible pairs \((s,t)\) has an edge exactly when \(t-s\in 2\mathbb Z/n\). It has one component for odd \(n\), two for even \(n\). The sharp difference rank is therefore \(2n-2\) or \(2n-3\), respectively, in **every** characteristic. The same proof on any finite abelian port group \(G\) gives \(2|G|-|G/2G|-1\). It also gives a literal bank of tests: keep all difference-direction seams and remove one sum-direction seam for each coset of \(2G\). No averaging or division by the port count is used.

## 4. A third direction creates genuine torsion

For \(q=p^r\ge4\) put ports in \(\mathbb F_q\). Choose three distinct nonzero slopes \(a,b,c\); for each slope take the \(q\) seams \(i-aj=s\) (or the corresponding \(b,c\) equation). Each is a permutation. After rescaling the first two labels by nonzero scalars, the cell identifies with \((x,y)\in\mathbb F_q^2\), with the three seam labels exactly \(x,y,x+y\). Indeed two distinct linear directions give invertible coordinates, and the third has both coefficients nonzero.

The rational span is the set of arrays
\[
 F(x,y)=f(x)+g(y)+h(x+y).
\]
The only representation ambiguity over \(\mathbb Q\) is adding constants whose sum is zero: evaluating at \(x=0\) and \(y=0\) reduces a zero representation to a homomorphism from the finite additive group to \(\mathbb Q\), necessarily zero. Hence the rank is \(3q-2\), or \(3q-3\) for contrasts.

For an array \(F\) in the rational span to be integral, its formula must vanish modulo 1. In \(\mathbb Q/\mathbb Z\), setting one argument zero now gives
\[
 \bar h(x+y)-\bar h(0)=(\bar h(x)-\bar h(0))+(\bar h(y)-\bar h(0)).
\]
Thus the normalized \(\bar h\) is a character of the additive group into \(\mathbb Q/\mathbb Z\). It is independent of the rational presentation up to the already-removed constant. Every such character occurs, by taking rational representatives for \(h\) and setting \(f=-h,\ g=-h\) after normalizing \(h(0)=0\). Its kernel is exactly the integer bank span: a vanishing character makes each coefficient function integral up to a constant, and the remaining total constant is an integer by evaluating one cell. The quotient of the saturated span by the actual integral span is therefore
\[
 \operatorname{Hom}((\mathbb F_q,+),\mathbb Q/\mathbb Z)\ \cong\ (\mathbb Z/p)^r.
\]
The contrast lattice has the **same** defect: each rational combination has constant row sum, and for an integer array that sum is an integer. Subtract that multiple of any one reference seam to make row sums zero without changing the quotient class. Hence the ordinary contrast rank \(3q-3\) drops by exactly \(r\) in characteristic \(p\), and by zero at any other prime.

For four ports over \(\mathbb F_4\), the contrast rank is nine over \(\mathbb Q\) but seven modulo two. For five ports, it is twelve over \(\mathbb Q\) but eleven modulo five. Thus adding directions can increase rational information while changing the integral gluing problem. This is a different source of torsion from asking a **single** Frobenius centralizer for only its even permutations. Here all matchings in each chosen family are allowed; the defect is in their joint linear span.

## What the dictionary carries forward

* One chart: two triangular tiles and one agreed strip reconstruct the full marked matrix.
* Two matching banks: global compatibility is a graph gradient condition; tree integration gives a primitive bank of generators.
* Three linear matching banks: pairwise coordinates are still fully independent, but triple compatibility can carry an additive residue character.
* Contraction must retain the shared frame, the choice of coefficient domain, and any integral residue class that a rational comparison erases. None of these finite statements constructs a comparison across places or an absolute shtuka.

## Replay

Exact modular ranks for cyclic reflection banks through thirteen ports and three linear directions at \(q=4,5,7\). The proof, not this finite replay, gives the Smith factors.

```js
function rank(rows,p){
 const m=x=>(x%p+p)%p,K=new Map;
 for(const row of rows){const a=row.map(m);for(let i=0;i<a.length;i++){if(!a[i])continue;
  if(K.has(i)){const w=K.get(i),c=a[i];for(let j=i;j<a.length;j++)a[j]=m(a[j]-c*w[j]);}
  else{let c=1;while(m(c*a[i])!==1)c++;K.set(i,a.map(x=>m(c*x)));break;}
 }}return K.size;
}
const seq=n=>Array.from({length:n},(_,i)=>i);
const family=(n,lab)=>seq(n).map(t=>seq(n*n).map(z=>+(lab(Math.floor(z/n),z%n)===t)));
const contrasts=L=>L.slice(1).map(a=>a.map((x,j)=>x-L[0][j]));
for(let n=2;n<=13;n++){
 const md=a=>(a%n+n)%n;
 const V=contrasts([...family(n,(i,j)=>md(i-j)),...family(n,(i,j)=>md(i+j))]);
 const R=2*n-1-(n%2?1:2);
 for(const p of [2,3,5,7,11])if(rank(V,p)!==R)throw Error("dihedral "+n+" "+p);
}
function m4(a,b){
 let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&4)a^=7;}return s;
}
for(const [q,ell,r,add,mul] of [
 [4,2,2,(a,b)=>a^b,m4],
 [5,5,1,(a,b)=>(a+b)%5,(a,b)=>(a*b)%5],
 [7,7,1,(a,b)=>(a+b)%7,(a,b)=>(a*b)%7]
]){
 const V=contrasts([1,2,3].flatMap(a=>family(q,(i,j)=>add(i,mul(a,j)))));
 const R=3*q-3;
 for(const p of [2,3,5,7,11])if(rank(V,p)!==R-(p===ell?r:0))throw Error("triple "+q+" "+p);
 print({q,ordinary:R,exceptionalPrime:ell,rankThere:R-r});
}
```
