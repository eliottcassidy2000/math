# From prime error to an all-order graph bound: Pascal thinning and no escape

**PROVED:** a prime-only implication from the square-root area bound to a polynomial bound on *every* Pascal row; exact +2 and doubling transport on these rows; and a true escape limit on **every** unbounded sequence of orders, even with both endpoint cells removed. **NOT a fresh proof of the prime error bound.** The actual Dirichlet all-order consequence uses the already verified Dirichlet result. The converse exclusion of off-line zeros is proved here for the row bound.

## 1. Which published mechanism is worth importing?

I compared the [Alpöge–Claude verification](https://math.mit.edu/~drew/grh/), the [shorter Sernau version and verification](https://math.mit.edu/~drew/shortgrh/), and [Liu's written account](https://arxiv.org/abs/2611.38136). They are not three independent arithmetic mechanisms: Liu follows Sernau's organization of the Alpöge construction. The route that does work starts with a signed finite-place contribution to a **common** lattice comparison, not a triangle count of unweighted primes. [Holtz](https://arxiv.org/abs/2612.03144) makes the prime-window-to-pole step unusually transparent, but explicitly does not derive the remaining arithmetic bound on the common column space. [Danesh's two-interval test](https://arxiv.org/abs/2611.10726) is a useful competing Weil-form detection criterion, not a derivation of its required bound on prime powers. [Park's manuscript and code](https://github.com/nllerpark/riemann-hypothesis-grh) emphasize orbital masses and integral determinants; I used them for comparison, not as a new independent verification.

The repository [already translates the lattice/rank comparison into signed tournament routes](collatz12_rh_tournament_proof_architecture_20261130/README.md). Its key budget, in that note's variables, is \(m\,\mathrm{rem}\le 7E+4\delta/D\). It needs simultaneous rank and covolume estimates; a network rendering does not prove them. Here I go **backward from its prime error output** to isolate the geometric test at every order and the exact location of the remaining work in a fresh graph-only proof.

## 2. A prime-only all-order bound

Start with ordinary primes or with the real first-prime weights
\(a_p=(\chi(p)+\bar\chi(p))\log p/2\) for a primitive Dirichlet character; take \(\delta=1\) in conductor one and zero otherwise. Averaging the conjugate logarithmic derivatives never cancels a zero pole: the multiplicities of coinciding zeros add. Put
\[
 A(x)=\sum_p a_p(x-p)_+-\delta x^2/2,\quad P(s)=\sum_p a_p p^{-s},
\qquad s(z)=\tfrac12+\sqrt{a(1-z)},\quad a=\tfrac94.
\]
In the slit chart let \(F(z)=a(\delta/(s-1)-P(s))/(2(s-\tfrac12))\). For \(F=\sum c_jz^j\) near zero define the weighted Pascal row
\[
 \nu_N(k)=\binom Nk\sum_{j=0}^{N-k}(-1)^j\binom{N-k}{j}c_{k+j},
 \qquad 0\le k\le N.
\]
This is the construction in the [first-prime escape theorem](grh_split_prime_pascal_escape_20261209.md) specialized to real Dirichlet rows, with no gamma or higher-prime-power inputs. Computing a row with only primes \(p\le16^N\) instead of the germ's entire prime series changes its \(\ell^1\) norm by \(o(1)\), uniformly in \(\chi\). Use the same Cauchy circle \(|z|=1/3\): \(|a_p|\le\log p\), so the old absolute-tail proof applies verbatim. The [separate square-atom theorem](grh_overnight_balance_20261209/SQUARE-ORBIT-PASCAL.md) describes the expense of restoring higher rows in a number-field completion; they are simply not needed here.

**All-order prime bound.** If for a nonnegative integer \(C\)
\[
              |A(x)|\ll x^{3/2}(1+\log x)^C ,
\]
then \(\|\nu_N\|_1\ll (N+2)^{C+1}\). This uses the prime estimate itself, not a positive measure inferred from the zeros.

For proof take \(I(s)=\int_1^\infty A(x)x^{-s-2}dx\). Initially for \(\Re s>1\), partial integration gives \(P(s)-\delta/(s-1)=s(s+1)I(s)+\delta(s+2)/2\). The prime bound continues \(I\) across \(\Re s>1/2\) and gives \(|I(s)|\ll\Delta^{-1}(1+\Delta^{-C})\), \(\Delta=\Re s-1/2>0\). In the reciprocal variable \(t=1/z\), integrate on a stadium of distance \(h=(N+2)^{-1}\) from \([0,1]\) as in the inherited escape theorem. The cell integrand is \(F(1/t)t^{k-1}(1-t)^{N-k}\); summing the absolute binomial weights contributes at most \((1+2h)^N\). The factor \(1/(|s-1/2||t|)\) is a constant times \((|t||1-t|)^{-1/2}\). On horizontal portions
\[
 \Delta\gg h/(|t|^{3/2}|1-t|^{1/2}),\qquad |s(s+1)|\ll 1+|t|^{-1}.
\]
The three factors together, using \(1/\Delta\), are \(O(h^{-1})\): the first-place singularity cancels. On the round caps, \(\Re(1-1/t)\ge0\) and \(\Delta\gg \sqrt{|1-t|/|t|}\); the same product is \(O(h^{-1})\) there too. Globally \(\Delta\gg h\), so the extra logarithmic cost is at most \(O(h^{-C})\). The linear principal-polynomial term has no worse bound. This proves the claim directly from the primes. In particular the usual verified Dirichlet square-root prime error with \(C=2\) gives \(O_\chi((N+2)^3)\) on all actual rows. For a proof with losses \(x^\epsilon\) for every \(\epsilon>0\), fix a sufficiently thin stadium first, use the error with \(\epsilon\) below its minimum \(\Delta\), and then shrink the stadium: the result is subexponential in row order. Those deductions do not provide a second proof of the input prime estimate.

## 3. Source, sink, two missing endpoint rows, and the +2 / doubling maps

At level \(N\), view \(k\) as the number of successes in a marked \(N\)-set. Add a source and a sink to read a signed row as mass injection and withdrawal; a negative mass may equivalently be carried on a second sheet. For \(M\ge N\), retain a uniformly chosen \(N\)-subset of the larger mark. Its transition from \(k\) to \(\ell\) is
\[
 K_{M,N}(k,\ell)=
       \frac{\binom{k}{\ell}\binom{M-k}{N-\ell}}{\binom MN}.
\]
Row vectors satisfy the **exact** identity \(\nu_MK_{M,N}=\nu_N\). Indeed on a test monomial \(t^k(1-t)^{M-k}\binom Mk\) this is just the binomial theorem, including for complex \(t\). Apply the linear functional \(t^j\mapsto c_j\). Picking subsets in stages proves \(K_{M,N}K_{N,J}=K_{M,J}\). Thus \(N\mapsto N+2\) and \(N\mapsto2N\) are two different exact refinements of the same marked state. They do not mean \(p\mapsto p+2\) or \(p\mapsto2p\) sends primes to primes. One can orient the cross-shore edges forward exactly on allowed comparisons, backward on the others, and read only marked forward routes; this makes a tournament presentation without altering the signed matrix.

Both endpoint states feed only endpoints under thinning; the two extreme output coordinates can be discarded. Write \(V_N=\sum_{0<k<N}|\nu_N(k)|\). Then
\[
 V_N\le V_M,\qquad \|\nu_N\|_1\le\|\nu_M\|_1 \quad(M\ge N).
\]
For the interior statement use the substochastic interior submatrix; the input endpoints cannot leak into it. This is the literal two-missing-coordinate theorem for this graph, not an identification with all unlabeled tiling rows. For the full real signed row \(\sum_k\nu_N(k)=c_0\), so the all-order bound can equivalently pay only the total negative load, \((\|\nu_N\|_1-c_0)/2\). It is a single scalar retaining a signed comparison against the common mass, not a bare triangle census.

After one +2 refinement the number of successes lost has three possible values \(0,1,2\). Three consecutive such steps have \(3^3=27\) compressed histories where six successes and six failures are available; only seven different cumulative losses occur, with counts \(1,3,6,7,6,3,1\). If the two deleted marks at each step are distinguished there are \(2^6=64\) success/failure words, with binomial cumulative counts instead. These are two different address spaces with the same terminal loss coordinate. This is a precise 27/ternary analogue of the [Collatz marked-history distinction](collatz12_rh_tournament_proof_architecture_20261130/README.md); it is not a derivation from the trajectory of 27. A different compression, keeping **two relational moments**, loses real data: the [fruit/third-moment control](parity_dual_cube_digits_singer_13_26_20261204/README.md) \((2,2,5)\) and \((1,4,4)\) agrees in sum and square sum but differs by 12 in cube sum. [Fruit elliptic curves](creation_numbers_20260925.md) require a marked arithmetic relation beyond that common shadow. In [magic squares of squares](magic_square_rank_cutoff_cubic_ternary_27_20261209.md), the two axial height Grams and all three marked points matter; a pairwise bound is not the determinant or its rank restriction. None of these controls supplies the prime error estimate.

## 4. An off-line zero forces escape on *every* unbounded order schedule

For a zero \(\rho\) to the right of the critical line let
\[
 t_\rho=\frac{a}{a-(\rho-\tfrac12)^2},\qquad
 S_\rho=|t_\rho|+|1-t_\rho|>1.
\]
As in the first-prime escape theorem, \(\Re t_\rho>0\); the normalized pole coefficient is a positive multiplicity times \(t_\rho\). Distinct off-line poles can accumulate only at 0, with \(S_\rho\to1\). The stronger result is a **full limit**, even after throwing away two endpoints:
\[
             \lim_{N\to\infty}(1+V_N)^{1/N}
               =\max\!\left(1,\sup_{\Re\rho>1/2}S_\rho\right).
\]
The formula is unchanged by the finite cutoff \(16^N\). Hence any unbounded sequence of row orders, however sparse, suffices to test the subexponential bound. This improves the previous row limsup and keeps the two endpoints unobserved.

For the upper bound use the inherited contour deformation and binomial estimate, which also bounds the full row. For the lower bound take any interior rational ray \(N=(u+v)j,\ k=uj\) with \(u,v>0\), and \(M_0=\max_{0\le x\le1}x^u(1-x)^v\). For a ray with at least one mode above \(M_0\), a sufficiently thin stadium gives a strictly smaller rate than the maximum \(\lambda=\max_\rho|t_\rho^u(1-t_\rho)^v|\). There are finitely many maximal modes. Equal phases merge without cancellation since the pole weights have positive real part. After division by \(\lambda^j\), the leading cell is a sum \(\sum_{i=1}^d w_i z_i^j\) of distinct unit phases plus \(o(1)\). Its \(d\) consecutive values cannot all be arbitrarily small: the constant Vandermonde matrix \((z_i^\ell)_{0\le\ell<d}\) is invertible and the input vector \((w_i z_i^j)_i\) has fixed nonzero norm. Stirling inserts a factor comparable to \(j^{-1/2}M_0^{-j}\) from the binomial weight. Thus in every sufficiently late block of \(d\) ray levels some interior cell has the full ray exponential size. Thinning lifts that lower bound to **every later** level, losing at most \(d(u+v)\) levels when using the last such block. Optimize the ray by taking \(u/(u+v)\) arbitrarily close to \(|t_\rho|/S_\rho\), as in the earlier entropy computation. This proves the full limit. The functional equation reflects an off-line zero to the right, so subexponential interior load excludes them all.

**No finite branch cutoff from geometry alone.** For any \(R\), take an artificial conjugate atom at \(t=(3+i)/5\) and \(\bar t\) with equal weights. There is a real polynomial \(h\) of degree \(\le R\) whose first \(R+1\) moments on \([0,1]\) equal the real moments of this pair (normalized to total mass one). The real moment matrix for \(1,x,\ldots,x^R\) is positive definite, since it is the integral of a real square. Start from Lebesgue measure; add the artificial pair with weight \(\epsilon>0\) and subtract \(\epsilon h(x)\,dx\). With \(\epsilon\) small the inside density remains positive. Every row through \(R\) is unchanged exactly, and later interior rows escape by the same bounded-block proof. This is not an arithmetic prime model; it shows why finite local rank, nonnegative early rows, and small local geometry cannot replace a proof of a uniform arithmetic bound.

The [degree-two / Petersen rooted simplex dictionary](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md) has the same useful separation: a marked root changes the dimension of the local simplex, and the \(3\to5\to7\) disjoint-face branch first loses Moore uniqueness at seven. The [Fermat/Platonic branch](fermat_pythagorean_moore_packets_20261204/README.md) and [plane-to-space overlap](platonic_fermat_berggren_overlap_20261206/README.md) are selection rules on their specific carriers, not grounds to stop testing prime rows. Here **cofinal orders** are enough, but no finite initial segment is. The planar three-tiling versus five-Platonic count should be kept on its curvature/local-link carrier; it is not the escape factor \(|t|+|1-t|\).

**Next arithmetic test.** Build a graph-native capacity bound for the *same* signed finite-place comparison used in the verified approach, with common rank and covolume retained through multiple refinements. The thinning theorem says exactly what is sufficient at the output: subexponential negative load (or interior absolute load) on one cofinal chain. It does not turn a finite topology or a second-moment encoding into that bound.

## Small exact replay

~~~js
const B=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x};
const assert=(b,m)=>{if(!b)throw Error(m)};
for(let M=0;M<20;M++)for(let N=0;N<=M;N++)for(let l=0;l<=N;l++){
 let x=0n;
 for(let k=0;k<=M;k++){
  const W=B(k,l)*B(M-k,N-l), a=B(M,k)*W;
  x+=a*2n**BigInt(k)*3n**BigInt(M-k);
  if(l>0&&l<N&&(k===0||k===M))assert(W===0n,"closed interior");
 }
 assert(x===B(M,N)*B(N,l)*2n**BigInt(l)*3n**BigInt(N-l)*5n**BigInt(M-N),"Bernstein thinning");
}
const h=Array(7).fill(0), micro=Array(7).fill(0);
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 h[a+b+c]++; micro[a+b+c]+=Number(B(2,a)*B(2,b)*B(2,c));
}
assert(h.join()==="1,3,6,7,6,3,1","three +2 levels");
assert(micro.join()==="1,6,15,20,15,6,1","64 microscopic words");
~~~
