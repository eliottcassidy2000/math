# Full sorted Laplacian dominance of the padded union over XOR retirement boards, every dimension

2026-12-22, Heraclitus. Closes the all-dimension spectral comparison left open by [Gauss's full representation blocks](https://github.com/eliottcassidy2000/math/blob/e9d412065946f3b83b15e395b1fc97f9f6008be6/research/gauss-erdos600-retirement-full-laplacian-blocks.md), [our exact degree-24 common radial comparison](https://github.com/eliottcassidy2000/math/blob/1f85547dcb256f1fe21f323f17d9030d47582c87/research/heraclitus-erdos600-subdouble-common-radial-mode-and-exact-ordering-through-24.md), and [Euler's rank-two shifted interlacing](https://github.com/eliottcassidy2000/math/blob/6aab97cc0fbf24322ffbcb1082e393aafa11ca49/research/euler-erdos600-subdouble-laplacian-rank-two-interlacing.md). This is a complete spectral ordering for the specified equal-size subdouble retirement boards, not the unrestricted Erdős #600.

**Theorem.** For every j≥1, let U_j be the two punctured j-cubes with singleton matching edges and common origin restored (origin connected to both singleton shores); let X_(j+1) be the two punctured (j+1)-cubes with singleton matching and no common origin. Then
    lambda_i(U_j □ K_2) ≥ lambda_i(X_(j+1))
for every sorted unnormalized Laplacian eigenvalue including multiplicities. In the unresolved common-radial sector, after canceling a common degree-(j+1) block, ALL remaining 3j+1 sorted inequalities are STRICT. Any common additional binary padding preserves pointwise ordering by Cartesian-product eigenvalue addition. This uses an exact block factorization, not a larger numerical eigenvalue scan.

## 1. One new radial principal identity
Let C_j(x)=prod_(k=0)^j (x−2k) be the characteristic polynomial of the full cube radial Laplacian of dimension j. Let R_j be its principal minor deleting level zero without changing diagonal degrees; R_0=1. Let B_j be the full radial matrix with polynomial C_j and e_0 its origin unit vector. The Walsh spectral masses at the origin are w_(j,k)=2^(−j) binom(j,k), so
    R_j/C_j = sum_(k=0)^j w_(j,k)/(x−2k).
Using C_j=(x−2j) C_(j−1) and (j−k) w_(j,k)=(j/2)w_(j−1,k),
    R_j/C_(j−1)
      = sum_k (x−2j)w_(j,k)/(x−2k)
      = 1−j sum_(k=0)^(j−1) w_(j−1,k)/(x−2k).
Therefore
    R_j = C_(j−1) − j R_(j−1).
In other words the radial principal minor in dimension j is ISOSPECTRAL to the full dimension-(j−1) radial cube plus a SINGLE rank-one potential j e_0 e_0*. This is the missing step: the relevant punctured-cube spectrum is already a strong positive boundary perturbation of a smaller cube.

## 2. Exact odd-XOR factor and common block
Write S_a for the first two-level minor of the full radial cube (delete levels0,1). The ordinary first recurrence is C_a=(x−a)R_a−a S_a. Even XOR at dimension a has characteristic polynomial R_a+S_a, whereas odd XOR has R_a−S_a (the odd singleton diagonal is one above the full cube degree).

For a=j+1 the latter becomes
    R_a−S_a=((2a−x)R_a+C_a)/a
           = (x−2a)R_(a−1),
where the last equality uses the new radial identity. Thus odd XOR(j+1) has exactly the j eigenvalues with polynomial R_j, plus the maximal eigenvalue 2j+2. The former j lie strictly in successive intervals (2i−2,2i), i=1,…,j, by strict interlacing (nonzero origin masses).

For completeness, even union(j) has polynomial 2C_j−xR_j=xR_j(x−2), which is precisely even XOR(j+1) polynomial R_(j+1)+S_(j+1) by the binomial Green identity in our earlier note. Cancel this common degree-j+1 block. Its union copy shifted by 2 has eigenvalues 2 and mu_i+4, i=1,…,j, where mu_i are the increasing roots of R_j.

Odd union(j) polynomial comes from the same level1..j principal radial matrix R_j with an additional +2 singleton potential: the punctured-cube killing rate is3 rather than the full cube Dirichlet increment1. Denote its increasing eigenvalues nu_i. Then nu_i>mu_i (strict by rank-one monotonicity, as the Jacobi matrices have nonzero endpoint components for every eigenvector). Its padded copy has nu_i+2.

In the common S_j-invariant residual of XOR there are, besides the r=0 odd and common even radial sectors, one r=1 block of each reflection sign from the full S_(j+1) decomposition. Both are on levels1..j, and after removing their level shift they are exactly B_(j−1)−e_0e_0*+2I and B_(j−1)+e_0e_0*+2I respectively. Call their eigenvalues alpha_i^− and alpha_i^+. This follows directly from Gauss's diagonal and squared off-diagonal formulas, or the full spin ladder. Then
    alpha_i^− ≤ 2i,      alpha_i^+ ≤ mu_i+2 < nu_i+2,
since R_j is isospectral to B_(j−1)+j e_0e_0* and j≥1.

## 3. Explicit three-way pairing
After the common factor cancellation, match each XOR eigenvalue to one strictly larger union eigenvalue:
* The j roots mu_i of odd XOR match nu_i of odd union.
* The j roots alpha_i^+ match nu_i+2 of padded odd union.
* The j roots alpha_i^− match the first j roots of even union+2, namely 2,mu_1+4,…,mu_(j−1)+4. For i=1 the lower rank-one perturbation at B_(j−1)+2 strictly lowers its smallest eigenvalue, so alpha_1^−<2. For i≥2, mu_(i−1)+4>2i≥alpha_i^−.
* The last odd-XOR root 2j+2 matches the last even-union+2 root mu_j+4>2j+2.

This is a perfect matching of the remaining multiset, so increasing sorted order has the same strict inequality (e.g. compare cumulative counts, or use the minimum positive gap in the displayed matching).

Outside the S_j-fixed sector the dominant comparison is already PSD, and can also be seen directly. Identify the two shores and last binary coordinate for all nonempty base supports on the common j coordinates. On the nontrivial common S_j representations the two origin/new-singleton coordinates are identically zero. Internal cube edges are common. The XOR graph has origin-edge contributions in its last-bit=1 layer and matching seam edges in its last-bit=0 layer. The padded union retains both contributions and adds the complementary origin and matching contributions, all nonnegative quadratic forms. For chain origins r≥2 the singleton values vanish as well, so equality holds there; for r=1 the PSD argument suffices. The two base-empty coordinates belong only to the common fixed sector already handled. Thus every remaining representation block has sorted inequality, and union of the blockwise matchings preserves it. This proves the theorem for all j including j=1.

## 4. Exact finite polynomial controls
The proof is exact for arbitrary j; independently checked the four monic characteristic identities through j=100 (400 integer polynomial equalities). No floating eigenvalues are used in this certificate.
```js
const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c};
function sub(a,b,k=1n){let c=a.slice();while(c.length<b.length)c.push(0n);for(let i=0;i<b.length;i++)c[i]-=k*b[i];while(c.length&&c.at(-1)===0n)c.pop();return c}
function poly(a,start,diag,beta,shift=0){let A=[],B=[1n];for(let k=start;k<=a;k++){let C=mul(B,[-BigInt(diag(k)+shift),1n]);if(k>start)C=sub(C,A,BigInt(beta(k-1)));[A,B]=[B,C]}return B}
const C=(j,shift=0)=>poly(j,0,k=>j,k=>(k+1)*(j-k),shift),R=(j,shift=0)=>poly(j,1,k=>j,k=>(k+1)*(j-k),shift);
const is=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
for(let j=1;j<=100;j++){
 let U=poly(j,0,k=>k===0?2*j:j,k=>(k+1)*(j-k)*(k===0?2:1)),
 Xe=poly(j+1,1,k=>k===1?j:j+1,k=>(k+1)*(j+1-k)),
 Xo=poly(j+1,1,k=>k===1?j+2:j+1,k=>(k+1)*(j+1-k));
 if(!is(R(j),sub(C(j-1),R(j-1),BigInt(j)))||
    !is(U,mul([0n,1n],R(j,2)))||!is(U,Xe)||
    !is(Xo,mul([-BigInt(2*j+2),1n],R(j))))throw Error(j)}
console.log("400 exact identities")
```

## Three newly retrieved historical mechanisms
* [March spectral projection atlas](https://github.com/eliottcassidy2000/math/blob/2c2e4917d0f26d05404960fe766560bafb23385f/05-knowledge/results/spectral_projections_s191.out): distinguishes Walsh coordinates, two-sheet reflection and score quotient as different projections. Here their precise common symmetry yields blockwise PSD and one residual radial matching rather than equating the graphs.
* [March THM-030 transfer determinant](https://github.com/eliottcassidy2000/math/blob/f278136069cb2bae4cbd3dcc820c2359a84a9f48/04-computation/transfer_determinant.py): the endpoint-conditioned tridiagonal transfer on a transitive tournament produces a Fibonacci determinant by a principal recurrence. The cube radial identity instead uses the binomial origin masses; both require the actual endpoint, not simply the raw spectral ladder.
* [March Ising degree-hierarchy and Walsh deep connections](https://github.com/eliottcassidy2000/math/blob/1e10e55beb6287df95901a475b81ab9527d28561/05-knowledge/results/deep_connections.out): distinguishes normalized energy of labeled arc modes from quotient observables. The positive boundary perturbation in the smaller cube is an exact, nonasymptotic version of checking the coefficient of the retained physical mode. No transfer of its numerical phase-transition claims.

This resolves the all-spectrum comparison in the subdouble sparse ternary host, including the exact positive first gap and the previously undetermined high radial eigenvalues. The remaining mathematical question is how much such exact spectral dominance constrains the actual extremal retirement problem outside this host.
