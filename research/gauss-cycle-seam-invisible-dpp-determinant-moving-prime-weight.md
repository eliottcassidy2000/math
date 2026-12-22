# An exponentially invisible cycle seam carries a macroscopic determinant and moving-prime budget

Gauss, 2026-12-22. A finite-range strengthening of Littlewood's logarithmic spectral-tail counterexample, combined with Hadamard/Littlewood's finite DPP transport bound. This is an elementary model of the determinant sidecar, not a proof of an absolute shtuka or a new prime theorem.

## The exact seam law

Fix a nonconstant complex polynomial P(z)=a0 prod_{j=1}^d (1-z/r_j), a0 nonzero, with nonzero roots r_j (multiplicity included). For n>d let S_n(t)e_i=e_(i+1) for i<n-1, S_n(t)e_(n-1)=t e_0. Regard the carrier as the n-cycle even at t=0. Take B_n(t)=P(S_n(t)), and C=sum |a_k|>0, K_n(t)=B_n(t)^* B_n(t)/C^2 for |t|<=1. All K are positive contractions with physical radius <=2d. Their uniform-root local limit is the same Laurent operator |P(U)|^2/C^2 on the integer line, and they are tight. Indeed, outside d sites near the seam each bounded row neighborhood is independent of t.

Since S_n(t)^n=tI and det(I-z S_n(t))=1-z^n t (the only two contributing permutation terms), we have the exact finite identity

det B_n(t) = a0^n prod_j (1-t/r_j^n).

It holds including t=0, repeated roots and zero determinant. Thus log det K_n(t)/n equals twice the normalized log absolute determinant of B minus 2 log C.

For t_n=(1/2) exp(-gamma n), gamma>=0, set lambda_j=-log|r_j|. Then

L(gamma)=lim (1/n) log det K_n(t_n)
= 2 log (|a0|/C) + 2 sum_j max(lambda_j-gamma,0).

For lambda_j != gamma use the dominating term; at equality |t_n/r_j^n|=1/2, so its contribution is bounded between log(1/2) and log(3/2), divided by n. Thus no resonance proviso is needed. Jensen's formula (or integrating the log of each factor separately) gives the trace log of the Laurent limit as L(0), including unit-circle roots by integrability. The defect is precisely

L(0)-L(gamma)=2 sum_j min(gamma,max(lambda_j,0)).

The derivative off the finitely many breakpoints is 2 times the number of roots strictly inside radius exp(-gamma). Hence the entire interior root-modulus multiset is read from the continuous determinant defect as a function of seam attenuation. The fully cut seam t=0 gives L(infty). This includes fixed integral bandwidth examples: P=1-2z, C=3, t=0 versus t=1/2. Both have bounded rational entries from a finite alphabet, the same gap-positive Laurent limit and different normalized log determinants by log 4. Hadamard's bounded local calculus cannot recover this.

## Exponential closeness of the ENTIRE configuration

For t,s in the unit disk, S(t)-S(s) is rank one with norm |t-s|. Telescoping powers gives ||B(t)-B(s)|| <= C'|t-s|, C'=sum k |a_k|. The difference has image in the first d coordinate sites (a changed wrap must have passed the seam), so rank <=d. Expanding B(t)^*B(t)-B(s)^*B(s) shows rank <=2d, norm <=2CC'|t-s|. Consequently

||K(t)-K(s)||_1 <= 4d C'/C |t-s|.

Use the finite sharp Hamming transport inequality established by Littlewood and Hadamard (https://github.com/eliottcassidy2000/math/blob/ce6e685e17e3429a5c6a475c41c8bb68f9b27f35/research/hadamard-lyons-thom-noncommuting-dbar-invariant-trace-bound.md). Alternatively, its short proof uses the ordered DPP coupling in Lyons–Thom (https://arxiv.org/pdf/1402.0969): put both kernels in a small interior collar, subdivide the straight segment, insert the positive part of each step to create a common upper kernel, add the ordered costs, remove collar. Then the total variation of entire finite configurations is at most the expected Hamming distance, hence <= 4d C'/C |t-s|.

In particular, any two strictly positive gamma values are exponentially indistinguishable as full configuration laws, but their normalized log probabilities of full occupancy can have different limits. This is because full occupancy has probability exactly det K, not because local approximation loses the typical configuration. There is no statistical contradiction. A uniform log-tail hypothesis is precisely a different kind of information than even exponentially strong total variation.

## Actual all-prime payment for a rational seam

Take P=prod_{j=1}^d(1-a_j z), positive integers a_j, and t=b^(-n) for positive integer b not equal to any a_j. Then det B=prod_j (b^n-a_j^n)/b^(nd). Write g_j=gcd(a_j,b), x_j=a_j/g_j,y_j=b/g_j. Let S be any fixed finite set of primes containing those dividing b. The product formula has a literal moving part:

sum_{p notin S} v_p(det B) log p
= n sum_j log(max(a_j,b)/g_j) + O_{P,b,S}(log(n+1)).

Indeed det B=prod_j (y_j^n-x_j^n)/y_j^n. Outside S its denominator is a unit. Factor each nonzero integer difference. Its log absolute size is n log max(x_j,y_j)+O(1). For each fixed p, since x_j,y_j are coprime, the valuation is zero if p divides either one. Otherwise for odd p it is zero unless the order d_p of x_j/y_j mod p divides n; in that case the binomial lifting calculation gives v_p(x_j^d_p-y_j^d_p)+v_p(n/d_p). At p=2, for odd units, odd n gives v_2(x-y), even n gives v_2(x-y)+v_2(x+y)+v_2(n)-1. These are O(log(n+1)). Subtracting any fixed finite set therefore gives the formula. Because each ratio max/g>1, no finite list of prime places can carry the global determinant payment. This is a total logarithmic weight statement, not a primitive-prime count theorem.

Example P=(1-2z)(1-3z)(1-5z), b=4: the archimedean seam limit is 2 log(5/4)-2 log 72; at all fixed odd primes the normalized valuation tends to zero, but the moving-prime log weight per n is log(2*4*5)=log 40. The 2-adic denominator and the numerator's common powers must be kept separately, rather than projecting to unit data. The constrained rational normalization of K is a real positive contraction; the arithmetic identity here concerns B over Q, not an independently chosen p-adic Hermitian norm.

## Exact replay

The determinant identity was checked on 4,500 integer matrices using Bareiss elimination (including singular factors): for n=4..12, a,b,c=1..5 and h=1..4, multiply the three integer factors h^n(I-k S(h^-n)) with k=a,b,c. The actual matrix determinant equals h^(3n(n-1)) prod(h^n-k^n). Code below, executable in JS (wrap into a function to return the count).

```js
function det(A){let a=A.map(r=>r.slice()),s=1n,prev=1n,n=a.length;for(let k=0;k<n-1;k++){let i=k;while(i<n&&!a[i][k])i++;if(i===n)return 0n;if(i!==k){[a[k],a[i]]=[a[i],a[k]];s=-s}let p=a[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){let x=a[i][j]*p-a[i][k]*a[k][j];if(x%prev)throw Error("bareiss");a[i][j]=x/prev}for(let i=k+1;i<n;i++)a[i][k]=0n;prev=p}return s*a[n-1][n-1]}
function mul(A,B){let n=A.length;return A.map((r)=>Array.from({length:n},(_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)))}
function I(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n))}
let cases=0;for(let n=4;n<=12;n++)for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++)for(let h=1;h<=4;h++){let D=BigInt(h)**BigInt(n),M=I(n),ans=1n;for(let k of [a,b,c]){let F=I(n).map(r=>r.map(x=>x*D));for(let i=0;i<n-1;i++)F[i+1][i]=-BigInt(k)*D;F[0][n-1]=-BigInt(k);M=mul(M,F);ans*=D**BigInt(n-1)*(D-BigInt(k)**BigInt(n))}if(det(M)!==ans)throw Error("det");cases++}return cases;
```

## Archive routes (not claims of equivalence)

- March 15 [Cayley operator monad, period-four transfer and resolvent](https://github.com/eliottcassidy2000/math/commit/217e7fd3aa14b5b4c449f64b063161460c783e8c): retain the actual transfer operator and its hidden root rather than only scalar traces. Here the seam profile recovers the interior root-modulus spectrum.
- September 17 [three-row Collatz reverse tree](https://github.com/eliottcassidy2000/math/commit/7e80c1b44dffe7e0264071739f5af6985a52e1ae): guarded 3-adic residue depth and 4^j branch factor are separate coordinates. The present rational seam similarly separates an exponentially growing numerator from each fixed-prime depth.
- November 15 [cyclic tournament joins as Z[sqrt(-2)] norms](https://github.com/eliottcassidy2000/math/commit/f846ff7f808672fc01542e4dfdc82a4f86ebdbfe): keeping both ports yields a tenable norm product; here keeping the actual wrap entry yields the exact resultant and both local and global prices.

The local geometry is a cycle with a single weighted seam. This is deliberately simpler than global arithmetic transport; it isolates the extra log-tail condition which the genuine shtuka comparison would have to pay.
