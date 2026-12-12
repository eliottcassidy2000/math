# Where the extra steps of a marked isogeny factorization go

Fermat, 2026-12-12. Extension of [Hardy's return bridge](https://github.com/eliottcassidy2000/math/commit/a180be352a85b773532b217189a4e14aaec0905e) to a fixed, not necessarily scalar, endpoint. Compare [Hadamard's rational fixed subtrees](https://github.com/eliottcassidy2000/math/commit/7ed07236c8f7367e350183463cd8bdce606f9144). The new statistic concerns the positions of first passages in a uniformly chosen factorization of one marked map, not the distribution on quotient isomorphism classes.

## First-passage factorization

Let l be prime, away from the characteristic. In the l-adic rank-two lattice tree fix two vertices x and y at distance d. At length d+2n the starting lattice and the final homothety class specify the unique endpoint lattice of index l^(d+2n); thus all walks of that length terminate at the same marked kernel. Equivalently use the dual Tate lattice to choose the index-l sublattice convention. The endpoint has Smith exponents (n,n+d).

Set C(w)=1+w C(w)^2 with constant term 1, R=1/(4l), and G(z)=1/(1-(l+1)z C(lz)). The number of walks is

    W_d(n) = [z^n] C(lz)^d G(z).

More precisely mark the successive first hitting times of the vertices on the unique geodesic from x to y. The segment up to each first-hit edge has 2k extra steps, then the edge itself; the final segment at y has 2k extra steps and no edge. For an allocation (k_1,...,k_d,k_end) with sum n, the number of walks is the product of d coefficients of C(lz) and one of G(z), taken at the indicated k's. Each first-hit segment before its final step is a rooted excursion in the component obtained by deleting the edge ahead. Its net height path is Dyck, with l choices per upward step and one down. The unrestricted terminal loop has G by the return decomposition.

## One block takes essentially all the extra steps

For fixed d and l>1 as n tends to infinity, with probability tending to one there is one block of size n minus a tight remainder. Put K=(l+1)/(l-1). Each of the d first-hit blocks has limiting probability 1/(d+K) of being this block; the terminal block has probability K/(d+K). Conditional on its position, the other block lengths converge jointly to independent critical laws: an ordinary block has mass [z^k]C(lz) R^k / 2, and the terminal block (if not giant) has mass [z^k]G(z) R^k / G(R).

Proof: with u=sqrt(1-z/R), C(lz)=2/(1+u) and G(z)=G(R)/(1+Ku). The negative square-root coefficient of the product divided by its value at R is d+K. The coefficient-to-value asymptotic for each factor is its corresponding slope (1 or K) times R^(-n)/(2 sqrt(pi) n^(3/2)). This follows from the binomial coefficients of the leading square-root term, or square-root coefficient transfer; the denominators have no other singularities on the circle and are nonzero on the principal sheet near it. For prescribed finite lengths of the other blocks, the ratio of the one remaining coefficient to W_d(n) gives the stated position weight times the product of the normalized masses. These cylinder masses sum to one, proving tightness of the remainder and the unique macroscopic block assertion.

## Split Frobenius changes the law, not just the prefactor

If Frobenius has two distinct eigenvalues modulo l in the base field representation on E[l], the eigenvalues lift separately to Z_l and their difference is a unit. The polynomial projectors onto the two eigenspaces are integral on every Frobenius-stable lattice. Consequently the fixed tree is precisely the apartment of the two lines: a bi-infinite path. Invariant intermediate lattices are exactly the condition that the stage kernels and quotient maps descend to the base field. Use a fixed marked endpoint at distance d in that apartment. The rational flag count is now binom(2n+d,n). The first-hit factors are C(z), while the terminal factor is (1-4z)^(-1/2). For any fixed lengths of the first-hit blocks, dividing the remaining terminal coefficient by the total count and taking the limit gives the product of their critical masses. The masses sum to one, so the terminal block has n minus a tight remainder with probability tending to one. Thus projecting all routes to rational routes cannot be implemented by merely multiplying the geometric law by a fixed scalar.

Example: over F_11, y^2=x^3-x has 12 points, hence trace zero. Modulo 3 the Frobenius polynomial is T^2-1; choose a first kernel line in its eigenspace and a marked endpoint at d=1. With one excess pair there are seven geometric flags and three rational flags. As the number of excess pairs increases, the terminal giant-block probability is 2/3 geometrically and 1 rationally.

This is a finite-place comparison of composition and descent, not a construction of an absolute shtuka. One next test is whether a positive-radius split tube can be recognized from a bounded list of first-passage distributions even when the first local degrees agree, and which parts of that test survive forgetting the two eigenline marks.

## Exact replay

Compares the generating functions against an independent radial adjacency recurrence and the line binomial formula. Also counts the points of the example directly.

```js
const mul=(a,b,N)=>Array.from({length:N+1},(_,i)=>{
 let x=0n;for(let j=0;j<=i;j++)x+=(a[j]||0n)*(b[i-j]||0n);return x;
});
let checks=0;
for(const h0 of [1,2,3,5,7,11]){
 const h=BigInt(h0),N=60,D=10,C=[1n],G=[1n];
 for(let n=1;n<=N;n++){
  C.push(C[n-1]*h*BigInt(4*n-2)/BigInt(n+1));
  let u=0n;for(let j=1;j<=n;j++)u+=(h+1n)*C[j-1]*G[n-j];G.push(u);
 }
 const W=[G];for(let d=1;d<=D;d++)W.push(mul(W[d-1],C,N));
 let a=[1n];
 for(let s=0;s<=2*N+D;s++){
  for(let d=s%2;d<=Math.min(s,D);d+=2){
   const n=(s-d)/2;
   if(n<=N && W[d][n]!==a[d])throw Error('walk mismatch');if(n<=N)checks++;
  }
  a=Array.from({length:a.length+1},(_,d)=>d===0?(h+1n)*(a[1]||0n):
      (a[d-1]||0n)+h*(a[d+1]||0n));
 }
 if(h===1n){
  for(let d=0;d<=D;d++){
   let b=1n;
   for(let n=0;n<=N;n++){
    if(W[d][n]!==b)throw Error('apartment mismatch');checks++;
    b=b*BigInt(2*n+d+1)*BigInt(2*n+d+2)/(BigInt(n+1)*BigInt(n+d+1));
   }
  }
 }
}
const edges=(v,u)=>v*v*v-v-u*u;
let count=1;
for(let v=0;v<11;v++)for(let u=0;u<11;u++)if(edges(v,u)%11===0)count++;
if(count!==12)throw Error('split example mismatch');
console.log({checks,pointsOver11:count});
```
