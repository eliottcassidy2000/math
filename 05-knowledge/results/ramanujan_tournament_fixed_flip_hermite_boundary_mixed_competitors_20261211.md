# The fixed-flip seventh-trace boundary has mixed signs on actual budgets

**PROVED.** In the width-1/n transition layers of the [four Hermite boundaries](hardy_tournament_fixed_count_arc_flip_seventh_trace_reversal_20261211.md), regular competitors need not all lie on the same side of the doubly regular reference. A single cyclic-triangle flip and the regular carousel give opposite signs. The effect is realized at integer fixed-flip budgets for a positive relative density of Paley prime orders; it is not a continuum interpolation artifact.

Use n≡3 mod 4, M=binom(n,2), s=M−2f for f uniformly chosen arcs to reverse, and y=s/√M. Work near a positive root r of He₄(y)=y⁴−6y²+3 (the negative roots follow by f↔M−f). Set u=n(y−r). For the competitor versus the doubly regular reference, write x_i for the squared skew eigenvalues off the all-ones line, S₂=Σ(x_i−n)², and θ=Σ x_i(x_i−n)²/S₂. With θ/M→q, the sign away from a zero leading coefficient in the bounded-u layer is that of

    He₄′(r) u + (q/5) He₆(r),
    He₆(r)=12(1−r²).

The single triangle flip has q=0. The carousel has q=4/5. Thus the two competitors straddle the reference whenever

    0 < u < U_r := −(4/25) He₆(r)/He₄′(r).

Both U_r are positive. At the inner root the flipped-triangle competitor is smaller and the carousel is larger, with the inequalities reversed at the outer root. The reference is neither a minimum nor a maximum at these budgets.

## Scaling and the two competitors

The prior exact formula has sign equal to that of (5n−16)μ₄+(θ−3n+11)μ₆, where μ_j is the expected product of j distinct reversal signs. Uniformly for bounded y, its Krawtchouk recurrence gives M^(j/2) μ_j=He_j(y)+O(M^−1) for fixed j. Multiply the bracket by nM²/(5n−16) and substitute y=r+u/n. The fourth term becomes He₄′(r)u+o(1); the sixth becomes (θ/M)He₆(r)/5+o(1), with uniform errors for bounded u. Evaluating y⁶−15y⁴+45y²−15 at r yields the shorter expression above.

Flip a directed triangle in the doubly regular board. It keeps the scores regular. There must be an outside vertex not attaching uniformly to the three triangle vertices: otherwise any pair in that triangle would have (n−3)/2 common outneighbors, contrary to (n−3)/4. For a suitable triangle vertex a, its two triangle neighbors have different signs into such an outside u. The (a,u) entry of the squared skew matrix changes by minus twice the sum of the old two paths through the other triangle vertices. The two first edges have opposite signs and the second edges have opposite signs, so that sum is ±2. Hence S₂≠0. The triangle perturbation has operator norm 2√3, so x_i≤(√n+2√3)² and θ/M→0.

For the carousel use the transitive skew matrix S, switched by the alternating ± sign vector. At odd n this is regular (the alternating prefix sums are zero and one), and in cyclic order its forward differences are the nonzero even residues, which after multiplication by 2^−1 give the usual carousel. The eigenvalues of S are i cot((2k+1)π/(2n)): subtracting adjacent row equations gives a geometric eigenvector of ratio (λ−1)/(λ+1), and the first row imposes its nth power −1. The squared eigenvalues divided by n² therefore tend at the two ends of the index range to 4/(π²(2k+1)²). Bounds by a constant times (2k+1)^−2 on each end give dominated convergence for moments of orders two and three. The n-terms in θ are lower-order, so

    θ/n² → (4/π²) [Σ_(k≥0)(2k+1)^−6]/[Σ_(k≥0)(2k+1)^−4] = 2/5.

For perspective q≤8/π²+o(1) for *every* tournament. Indeed, to maximize the Rayleigh form z* iD z bound each summand by 2|Im(z̄_i z_j)|. Reflect individual phases into a common half-circle and sort them, making every imaginary part have the same sign for i<j. The bound is then the quadratic form of a transitive skew matrix with the appropriate overall sign, and its maximum is cot(π/(2n)). So all competitors have the same sign once u is above (10/π²)U_r by a fixed margin, or once u is below zero by a fixed margin. The small interval between the carousel threshold and this upper bound is not classified.

## Actual integer budgets at prime orders

Take n=p≡3 mod 4, giving a Paley doubly regular reference. M is odd. For each r take s to be the first odd integer above r√M (the nearest budget on the increasing-y side). The spacing in u is asymptotic to 2√2. The fractional parts of

    (r√M−1)/2 = [r/(2√2)]p − r/(4√2) − 1/2 + O(1/p)

are equidistributed on [0,1] over these primes: the linear coefficient is irrational since its square is (3±√6)/8. Use [Vinogradov’s primes-in-progressions fractional-part theorem](https://www.mathnet.ru/links/6f5251773070a4a26ce075cb67a67d21/im3453.pdf#page=9), or first its exponential-sum conclusion and then Weyl. The O(1/p) shift does not change a limiting interval frequency. Thus u is asymptotically uniform on [0,2√2]. The two displayed competitors have opposite signs at that first budget on a relative fraction U_r/(2√2) of these primes: approximately **4.197%** at the inner root and **13.205%** at the outer root. To pass from compact subintervals to the claimed fractions, remove arbitrarily small neighborhoods of 0 and U_r and then use equidistribution; the sign limits are uniform on the rest. These fractions describe the two specific competitors, not all regular extremizers.

## Archive and replay

The [March Hamming-layer note](https://github.com/eliottcassidy2000/math/commit/3c95d4b498de88f482e8859fc02b6cd557dc08c3) fit a first Krawtchouk correlate to Hamilton counts; it did not prove an eigenfunction statement. Here the exact degree-four/six transfer is for seventh closed-walk trace. Read [Vinogradov Theorems 1–2](https://www.mathnet.ru/links/6f5251773070a4a26ce075cb67a67d21/im3453.pdf#page=9) at the stage passing from the fixed-congruence exponential sum to fractional-part counting. That step is needed only to put actual integer budgets into the shrinking continuum window. The tournament spectrum portion is deterministic.

Exact replay uses small integer Gram products (within safe JS integers here) and BigInt for the noise comparison. In particular (p,f)=(71,1224) gives signs (−,+) and (127,3896) gives (+,−), in order triangle flip, carousel.

~~~js
const bin=(n,k)=>{let t=1n;for(let j=1;j<=k;j++)t=t*BigInt(n-j+1)/BigInt(j);return t;};
function eigMom(D){
 const n=D.length,G=Array.from({length:n},()=>new Int32Array(n));
 for(let i=0;i<n;i++)for(let j=i;j<n;j++){
  let x=0;for(let k=0;k<n;k++)x+=D[i][k]*D[j][k];G[i][j]=G[j][i]=x;
 }
 let r4=0,r6=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  r4+=G[i][j]**2;
  let w=0;for(let k=0;k<n;k++)w+=G[j][k]*G[k][i];r6+=G[i][j]*w;
 }
 return [BigInt(r4),BigInt(r6)];
}
function ans(n,s){
 const M=n*(n-1)/2, qu=new Set(Array.from({length:n-1},(_,i)=>(i+1)**2%n));
 const mat=f=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:(f((j-i+n)%n)?1:-1)));
 const D=mat(x=>qu.has(x)), C=mat(x=>x<=((n-1)>>1));
 let b=1;while(!(D[1][b]===1&&D[b][0]===1))b++;
 for(const [i,j] of [[0,1],[1,b],[b,0]]){D[i][j]*=-1;D[j][i]*=-1;}
 let p=1n,q=BigInt(s),ps=[p,q];
 for(let j=1;j<6;j++){[p,q]=[q,(BigInt(s)*q-BigInt(M-j+1)*p)/BigInt(j+1)];ps.push(q);}
 return [D,C].map(A=>{
  const [R4,R6]=eigMom(A),N=BigInt(n),r=BigInt(2*M);
  const S2=R4-N*N*(N-1n),U=R6-2n*N*R4+N*N*r;
  if(S2<=0n)throw Error("spectral defect");
  return Math.sign(Number(BigInt(5*n-16)*S2*ps[4]*bin(M,6)+(U-BigInt(3*n-11)*S2)*ps[6]*bin(M,4)));
 });
}
for(const [n,s,a,b] of [[47,77,1,1],[71,37,-1,1],[127,209,1,-1],[151,79,-1,1],[167,275,1,-1]]){
 const v=ans(n,s);if(v[0]!==a||v[1]!==b)throw Error(n);
 console.log(n,(n*(n-1)/2-s)/2,v);
}
~~~
