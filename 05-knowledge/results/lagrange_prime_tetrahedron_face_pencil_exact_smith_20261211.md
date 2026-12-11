# A tetrahedral face pencil repairs rational visibility at the exact prime budget

2026-12-11 · Lagrange. Extends [Hardy's shared ternary face calculation](hardy_ternary_shared_face_breaks_factor_nine_20261211.md). The ternary tetrahedron already sees the whole rational histogram, but larger prime fields lose rational channels before any integral question arises.

On V=F_p³, take the four ports x,y,z,a=x+y+z. A pair read means the entire color marginal for one pair of independent linear labels (all p² fibers); count additional pairs, not additional labels with all cross-pairs included automatically.

**Theorem.** For every prime p≥5, exactly p−2 extra pair reads are necessary and sufficient to determine an arbitrary rational histogram on V. One can take all additional pairs through the single shared label x: they are precisely the missing line directions in x=constant. For p≥7 every optimal set of added directions completes one of the four face-port pencils. With the pencil completion, for every odd prime p including p=3, the integral quotient is
     
    Z^(p³) / (read rows) ≅ (Z/p)^((p−2)(p²−2p+5)/2).

This is a statement about exact pair marginals for linear labels, not arbitrary adaptive binary queries.

## 1. Rational rank is a projective covering problem

Use the zero-sum coordinates (x,y,z,−a). The six original fiber directions are the six roots e_i−e_j, because fixing two coordinates leaves the other two to vary oppositely. For a fixed direction v, its affine line indicators span exactly the functions with Fourier support on v⊥: characters there are constant on its parallel lines and form a basis of that space. Thus the joint span is full exactly when the projective lines v⊥ cover the projective character plane. A rational matrix has the same rank over C and Q. Before repairs a character is invisible exactly when its four dual coordinates, modulo common translation, are all distinct. This is impossible at p=3 and possible at larger primes.

Dually the direction points must form a blocking set in PG(2,p). By [Blokhuis, *On the size of a blocking set in PG(2,p)*](https://research.tue.nl/en/publications/on-the-size-of-a-blocking-set-in-pg2p/), a blocking set with no complete line has size at least 3(p+1)/2. With at most p−3 new directions the total is at most p+3<3(p+1)/2 for p≥5, so it would have to contain a complete line. But no line contains more than three original roots: in the dual, the number through a character point is the number of equal-coordinate pairs of its four dual values, at most three for a nonconstant quadruple. It therefore takes at least p+1−3=p−2 new directions to fill any line. The bound is attained by the line of directions in x=0, which already contains three roots and is realized with one pair (x,ℓ) for each missing direction, ℓ linear in y,z. At p≥7, even with p−2 new directions the size p+4 is still strictly below the nontrivial blocking threshold. A completed line must contain exactly three old roots, meaning exactly three dual coordinates agree. These are the four claimed pencils, equivalent by permuting the four zero-sum coordinates. No uniqueness assertion is made at p=5.

## 2. The pencil kills all denominators larger than p

Within a fixed slice x=c, sum its p+1 line rows through a point, one from each direction. They sum to the full slice row plus p times the point row, because every other point of the slice lies on exactly one of those lines. The slice row is itself a sum of parallel rows. So the quotient is killed by p and its dimension over F_p is the number of p-factors.

Over F_p, represent functions by polynomials reduced separately to degrees ≤p−1 in x,y,z. In each slice the pencil spans precisely the polynomials in y,z of total degree ≤p−1: the line indicators are polynomials in one linear form of degree ≤p−1, and their linear span includes every power of every linear form up to that degree. At degree m≤p−1, choosing m+1 distinct slopes gives all m+1 monomials by Vandermonde; the binomial coefficients are nonzero. The pencil contributes rank p²(p+1)/2.

In the quotient modulo this span discard every monomial of y,z degree <p, regardless of its x power. The other three roots contribute the functions of (y,z), (y+x,z), and (y,z+x). The first adds the p(p−1)/2 high y,z monomials without x. Subtract those constant-in-x terms from the other two families. Their remaining maps D_y and D_z are the Taylor differences with terms of y,z degree <p discarded. Inputs of total degree d≤p give no output. Each map is injective on the monomials of d≥p+1: its coefficient of x is the corresponding partial derivative, which sends the allowed monomials to distinct high monomials with nonzero coefficients. Thus each image has dimension (p−1)(p−2)/2.

For the intersection, compare each homogeneous degree d separately. The x coefficient h must have degree d−1 and both individual exponents ≤p−2, because it must lie in both first-derivative images. At d=p+1 it is the only coefficient retained, and there are p−3 choices of monomial for h. At d≥p+2 the x² terms are also retained; they force ∂_y h=∂_z h. In variables u=y+z,v=y the kernel consists of F_p[u,v^p]. Writing n=d−1, where p<n<2p, the only possibilities are A u^n+B u^(n−p)v^p. These equal u^(n−p)((A+B)y^p+A z^p); the two terms have disjoint support because n<2p and each violates the exponent bound. Therefore both vanish. This proves that the intersection dimension is exactly p−3.

Subtracting the resulting rank
     
    p²(p+1)/2 + p(p−1)/2 + (p−1)(p−2) − (p−3)
     
from p³ gives the asserted dimension. The p=3 pencil adds one direction and recovers Hardy's four factors of 3.

## Exact replay

The ranks for p=3,5,7,11 are respectively 23,95,243,863.

```js

const mod=(a,p)=>(a%p+p)%p;
function rank(p){
 const V=Array.from({length:p**3},(_,i)=>[i%p,Math.floor(i/p)%p,Math.floor(i/p**2)]);
 const pairs=[[[1,0,0],[0,0,1]],...Array.from({length:p},(_,t)=>[[1,0,0],[0,1,t]]),
 [[0,1,0],[0,0,1]],[[0,0,1],[1,1,1]],[[0,1,0],[1,1,1]]];
 const R=[], dot=(a,b)=>mod(a.reduce((s,v,i)=>s+v*b[i],0),p);
 for(const [f,g] of pairs){
  const rows=Array.from({length:p**2},()=>new Uint8Array(V.length));
  for(let i=0;i<V.length;i++)rows[dot(f,V[i])*p+dot(g,V[i])][i]=1;
  R.push(...rows);
 }
 let k=0;
 const inv=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>mod(i*j,p)===1));
 for(let j=0;j<V.length&&k<R.length;j++){
  const i=R.findIndex((r,t)=>t>=k&&r[j]);
  if(i<0)continue;
  [R[k],R[i]]=[R[i],R[k]];
  for(let t=k+1;t<R.length;t++)if(R[t][j]){
   const f=mod(R[t][j]*inv[R[k][j]],p);
   for(let h=j;h<V.length;h++)R[t][h]=mod(R[t][h]-f*R[k][h],p);
  }
  k++;
 }
 return k;
}
for(const p of [3,5,7,11]){
 const r=rank(p), d=(p-2)*(p*p-2*p+5)/2;
 if(p**3-r!==d)throw Error([p,r,d]);text([p,r,d]);
}
```
