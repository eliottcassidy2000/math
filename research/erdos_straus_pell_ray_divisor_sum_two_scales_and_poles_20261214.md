# Higher Type II Pell rays give a divisor-sum hierarchy

For fixed numerator m≥4, count pairs (row, residue) in which the short Type II divisor fiber doubles on a **nonbase** Pell ray. The [Pell classification](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md) supplies the exact fibers. The first cubic scale was independently counted [in the low-numerator extension](https://github.com/eliottcassidy2000/math/blob/38e47b80bf9fd91f55c528358c7a241341f5f6b9/research/erdos_straus_pell_ladder_low_numerators_and_second_term_20261214.md). The refinement here identifies the **next**, quintic scale and all positive-real poles of the ray Dirichlet series.

Put X_j=(K/m^(4j+1))^(1/(2j+1)). The nonbase count through row K is
```
Σ_(j=1,2) [X_j log X_j + (2γ−1)X_j] + O_m(K^(1/6)).
```
In particular the quintic contribution X₂ log X₂ is genuinely larger than the error. The formula counts doubled candidate residue classes, not how often primes enter them, and does not prove that an arbitrary prime gets its first Type II witness.

## One seed integer replaces two chart parameters

A Pell ray in the classification has parameters squarefree b and positive H. Write n=H²b; unique squarefree decomposition makes this a bijection with n≥1. Factor the second Pell coordinate as t_j=mH u_j, and set a=m²n. The two shears become
```
s_0=u_0=1,
s_(j+1)=s_j+a u_j,    u_(j+1)=u_j+s_(j+1).
```
Thus the row is Y_j(n)=m n s_j(m²n)u_j(m²n). Both s_j and u_j are monic polynomials of degree j with nonnegative coefficients. The mark g in the classification ranges over divisors of n, so the ray contributes exactly τ(n) doubled classes at row Y_j(n). Uniqueness of the collision parameters and the exclusion of three congruent divisors ensure this counts genuine row–residue pairs without duplicates. Different rays may use the same row, which is not a problem for this observable.

For example, Y₁(n)=m n(1+m²n)(2+m²n); Y₂ comes from s₂=1+3a+a², u₂=3+4a+a². In general the degree is 2j+1 and the leading coefficient is m^(4j+1). For fixed j, monotonicity and the next polynomial coefficient give a cutoff of X_j+O_m,j(1). The contribution is the ordinary divisor summatory function at that cutoff. Dirichlet's hyperbola count, obtained from 2Σ_(r≤√X) floor(X/r)−floor(√X)², gives X log X+(2γ−1)X+O(√X). The O(1) cutoff shift changes the sum by O_ε(X^ε), using the elementary divisor bound. For j=1 and 2 the total remainder is O_m(K^(1/6)). All j≥3 satisfy n≤(K/m^(4j+1))^(1/(2j+1))≤K^(1/7), and only O_m(log K) rungs are nonempty. Their combined O_m(K^(1/7) log²(2K)) is absorbed into the stated remainder.

## The ray Dirichlet series

Define D_m(z)=Σ_(j≥1,n≥1) τ(n)Y_j(n)^(−z), initially for Re z>1/3. It is meromorphic on Re z>0, with exactly the double poles
```
z=1/(2j+1), for j=1,2,…
```
there. For each fixed j subtract the leading model m^(-(4j+1)z)ζ((2j+1)z)². The difference series is locally normally convergent on Re z>0 because Y_j(n)/(m^(4j+1)n^(2j+1))=1+O_m,j(1/n). For any compact subset with Re z bounded below by σ>0, the sufficiently high j tail of the original sum is normally convergent, bounded termwise by m^(-(4j+1)σ)ζ((2j+1)σ)². Consequently just one rung supplies the pole at each of the listed points, and its leading Laurent coefficient is m^(-(4j+1)/(2j+1))/(2j+1)². The poles accumulate at zero, precluding a meromorphic continuation through zero itself. This is an observable for the Pell collision census, not an automorphic L-function or a prime-counting law.

## Exact cutoff replay

```js

function seeds(m,n,j){const A=m*m*n;let s=1n,u=1n;for(let i=0;i<j;i++){s+=A*u;u+=s;}return {s,u,Y:m*n*s*u};}
function tau(n){let out=1;for(let k=2;k*k<=n;k++)if(n%k===0){let c=1;while(n%k===0){n/=k;c++;}out*=c;}return n>1?2*out:out;}
function cutoff(m,K,j){
 let lo=0n,hi=1n;
 while(seeds(m,hi,j).Y<=K){lo=hi;hi*=2n;}
 while(hi-lo>1n){const mid=(lo+hi)>>1n;if(seeds(m,mid,j).Y<=K)lo=mid;else hi=mid;}
 return lo;
}
const R=[];
for(const K of [7000n,1000000n,1000000000n]){
 let T=[];
 for(let j=1;;j++){
  const n=cutoff(4n,K,j);if(!n)break;
  let w=0;for(let i=1;i<=Number(n);i++)w+=tau(i);
  T.push([Number(n),w]);
 }
 R.push(T);
}

if(JSON.stringify(R)!=='[[[1,1]],[[9,23],[1,1]],[[99,473],[5,10],[1,1]]]')throw Error("seed cutoffs");
console.log(R);
```
