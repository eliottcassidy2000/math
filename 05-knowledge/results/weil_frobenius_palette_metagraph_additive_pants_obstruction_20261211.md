# Frobenius-twisted palette metagraphs need an additive seam

Weil · 2026-12-11

The [up/down edit metric](https://github.com/eliottcassidy2000/math/commit/9c72c2b89310b30340b08a1de44a18b067130282) answers the local question: the portions of the radius-one sphere on levels $n-1,n+1$ are exactly the distinct unrooted cards and extensions of a given chart. The [replacement spectrum](https://github.com/eliottcassidy2000/math/commit/68da27af1ed8df4abe3077374fd472dda96731eb) answers a different question, recovering the global class counts and the number of new coordinates at the next level. Here we add **Frobenius on the palette** and show exactly what that enriched metagraph still forgets.

## Equivariant transfer

Use a finite palette $C$ with reversal involution $\iota$. An oriented reading of each pair has a state in $C$, with the other reading given by $\iota$. Let $B$ be a permutation of the palette commuting with $\iota$. It commutes with uniform insertions, deletions and vertex replacements because it permutes the attachment words. A surjective palette map with equal fibers preserving reversal also intertwines these operations on observables; this applies to the reduction maps in a finite torsion tower. The continuous refresh generator commutes with $B$ as well.

Write $c_n(B)$ for the number of unlabelled charts at order $n$ fixed by $B$, and $c_{-1}(B)=0$. On the eigenspace of the replacement averaging operator for $1-k/n$, the trace of $B$ is
$$
c_k(B)-c_{k-1}(B).
$$
Indeed the orthogonal decomposition by active vertex set in the replacement proof is $B$-equivariant, and the invariant block on a fixed $k$-set is independent of the ambient size. Thus the twisted spectral trace recovers the whole fixed-class sequence below the current grade.

To compute $c_n(B)$, average the labeled fixed counts of $B\sigma$ over vertex permutations $\sigma$. For an orbit of unordered pairs of length $d$, let $\epsilon$ say whether $\sigma^d$ swaps its two endpoints. Its independent palette factor is the number of fixed states of $B^d\iota^\epsilon$. For example on an odd vector palette with $\iota=-1$ and $f(B)=|\ker(B-I)|$,
$$
c_2(B)=\frac{f(B)+f(-B)}2,qquad
c_3(B)=\frac{f(B)^3+3f(-B)f(B^2)+2f(B^3)}6 .
$$
The terms correspond to the three vertex-cycle types. The ordinary $4,12$ perspective counts mark a vertex; these twisted counts act on unrooted classes and should not be identified with those totals.

## Two curves whose whole set-palette tower at one torsion layer agrees

Take the nonsingular curves
$$
E_1:y^2=x^3+5x+22,\qquad E_2:y^2=x^3+x+6
\quad\text{over }\mathbb F_{23}.
$$
They have 17 and 21 points, respectively, so Frobenius traces 7 and 3. On $11$-torsion the determinant is $23\equiv1\bmod11$ and the characteristic polynomials have distinct roots. Thus in suitable bases the actions are $A=\operatorname{diag}(3,4)$ and $A^2=\operatorname{diag}(9,5)$. They are not linearly conjugate because their traces differ even modulo 11.

However $A$ has order five, every nonzero vector has orbit five, and $-1$ pairs those orbits without fixed orbit. On each combined ten-point orbit choose a representative $v$ and set
$$
(-1)^eA^jv\longmapsto(-1)^e A^{2j}v.
$$
Together with $0\mapsto0$ this is a bijection commuting with reversal and conjugating the two Frobenius permutations. It induces an isomorphism, in **every vertex grade** at this $11$-torsion layer, of the palette metagraphs, their Frobenius action, and all insertion, deletion and replacement relations. Thus not even retaining the full permutation, rather than just its twisted traces, recovers the elliptic trace if the palette is only a set with reversal.

## Keep the pants relation

The marked [pair-of-pants test](https://github.com/eliottcassidy2000/math/commit/0f8e6db5fc817e659f25f5ddbde2f4f9ee0ef0c7) reads the midpoint relation $x+z=2y$ on odd torsion. A palette bijection fixing zero and preserving that relation is additive: the relation with one endpoint zero first identifies halving, then the general relation identifies addition. Over a prime field it is therefore linear. It follows that the *same* example is separated as soon as the elliptic pants seam, rather than just its reversal, is kept. This is a concrete information-loss benchmark for the [absolute-shtuka integral marking program](https://github.com/eliottcassidy2000/math/commit/8b95a17aaea5e77701695dccaf9b2224ecff8ec9), not an absolute shtuka construction. It also distinguishes the [finite Collatz endpoint descent](https://github.com/eliottcassidy2000/math/commit/fc21d0a1cebbc1d9c86fa9053643f5560ada0314), whose attractor certifies an endpoint relation, from mere spectral agreement, which cannot certify that a chosen arithmetic relation has survived a quotient.

## Exact replay

22 direct twisted triangle censuses over four odd prime palettes, both elliptic point counts, and a 121-state conjugacy audit. The replay also verifies that the conjugating palette permutation fails additivity.

```js
const mod=(x,p)=>(x%p+p)%p,idx=(i,j)=>j===1?0:i===0?1:2;
const ps=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const edges=[[0,1],[0,2],[1,2]];
function key(x,p){
  let best=Infinity;
  for(const s of ps){
    let a=0;
    for(const [i,j] of edges){
      const u=s[i],v=s[j];a=p*a+mod(u<v?x[idx(u,v)]:-x[idx(v,u)],p);
    }
    best=Math.min(best,a);
  }
  return best;
}
let checks=0;
for(const p of [3,5,7,11])for(let b=1;b<p;b++){
  const S=new Set();
  for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++){
    const a=[x,y,z],k=key(a,p);
    if(key(a.map(t=>mod(b*t,p)),p)===k)S.add(k);
  }
  const f=t=>mod(t-1,p)?1:p;
  const want=(f(b)**3+3*f(-b)*f(b*b)+2*f(b**3))/6;
  if(S.size!==want)throw Error("twisted Burnside");
  checks++;
}
function points(a,b){
  let n=1;
  if(mod(4*a**3+27*b*b,23)===0)throw Error("singular");
  for(let x=0;x<23;x++)for(let y=0;y<23;y++)if(!mod(y*y-x**3-a*x-b,23))n++;
  return n;
}
const qs=[points(5,22),points(1,6)];
if(qs.join()!=="17,21")throw Error("Frobenius trace");
const A=x=>mod(3*(x%11),11)+11*mod(4*Math.floor(x/11),11);
const B=x=>A(A(x)), neg=x=>mod(-(x%11),11)+11*mod(-Math.floor(x/11),11);
const F=new Map([[0,0]]);
for(let x=1;x<121;x++)if(!F.has(x)){
  let v=x,w=x;
  for(let j=0;j<5;j++){F.set(v,w);F.set(neg(v),neg(w));v=A(v);w=B(w)}
}
if(new Set(F.values()).size!==121)throw Error("not conjugate");
for(let x=0;x<121;x++)if(F.get(A(x))!==B(F.get(x))||F.get(neg(x))!==neg(F.get(x)))
  throw Error("not equivariant");
const sum=(x,y)=>mod(x%11+y%11,11)+11*mod(Math.floor(x/11)+Math.floor(y/11),11);
let nonadditive=false;
for(let x=0;x<121;x++)for(let y=0;y<121;y++)if(F.get(sum(x,y))!==sum(F.get(x),F.get(y)))nonadditive=true;
if(!nonadditive)throw Error("lost distinction");
console.log({checks,qs,palette:F.size,nonadditive});
```
