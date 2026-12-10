# Ternary Pollock: every local density, and the ordinary product asymptotic

For $T_m=m(m+1)(m+2)/6$, every integer target is a sum of three such numbers **modulo every modulus**. This does not assert equality over the integers. For each positive fixed $n$, write $\delta_p(n)$ for the Haar-normalized ternary density. The ordinary positive prime product has the exact asymptotic
$$
\prod_{p\le X}\delta_p(n)\ \sim\ e^{\gamma\kappa} C_n(\log X)^\kappa,\qquad
\kappa=2\mathbf1_{\{n \text{ itself tetrahedral}\}},
$$
where $C_n>0$ is the value at $s=1$ of $\zeta(s)^{-\kappa}\prod_p[1+(\delta_p(n)-1)p^{1-s}]$. Thus away from single tetrahedral targets the ordinary product converges, not just its deformation. The claims refine the [good-prime Picard pole calculation](https://github.com/eliottcassidy2000/math/blob/b4c3802eaf434a148d781c019295702d7aac1f4b/05-knowledge/results/pollock_ternary_cubic_surface_picard_pole_20261210.md), not the [global Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. No modular obstruction, even on the bad discriminants

Use $x=m+1$ and $F(x)=x^3-x$, so $T_m=F(x)/6$. For $p\ge5$, the image $R=F(\mathbb F_p)$ is symmetric and has at least $\lceil p/3\rceil$ elements. Cauchy–Davenport yields $|3R|\ge\min(p,3|R|-2)$. If $p=1\bmod3$ this gives $p$; if $p=2\bmod3$ it gives at least $p-1$, and the one possible missing class is incompatible with symmetry and $0\in 3R$. Moreover a critical input $a$ of $F$ has $3a^2=1$ and can be replaced by $-2a$: $F(-2a)=F(a)$ and $F'(-2a)=3\ne0$. Every target therefore has even a solution with all three derivatives nonzero. It lifts to every power of $p$.

At $3$, restrict $x=r+3z$ to any one of its three residue classes. The function $F(x)/6$ is a polynomial in $z$ over $\mathbb Z_3$ with constant nonzero slope modulo $3$ and all higher coefficients divisible by $3$. Hence it carries uniform $z$ to uniform $\mathbb Z_3$. At $2$, the even chart $x=2z$ gives $(4z^3-z)/3$, again measure-preserving onto $\mathbb Z_2$. The odd chart $x=2u+1$ gives $F(x)/6=(2/3)u(u+1)(2u+1)$. On each parity of $u$, division of this expression by $4$ has unit linear slope modulo $2$ and lifts bijectively. Thus a single summand has distribution $\tfrac12\mathrm{Haar}(\mathbb Z_2)+\tfrac12\mathrm{Haar}(4\mathbb Z_2)$. Cubing by convolution yields
$$
\delta_3(n)=1,\qquad \delta_2(n)=\frac78+\frac12\mathbf1_{4\mid n}.
$$
These densities use $p^j$ times the Haar probability of the target modulo $p^j$, not an assumption that $F(x)/6$ is a polynomial over $\mathbb Z_p$ before going to charts. The finite-level factor at 2 is $7/8+2^{\min(j,2)}\mathbf1_{2^{\min(j,2)}\mid n}/8$. The separate prime-power solutions combine by CRT on the three inputs, with an extra input digit at 2 and 3 to account for division by 6. Representatives can always be taken with $x\ge1$.

## 2. Closed formula for bad odd-prime balls

Let $N_p(n)=\#\{(x,y,z)\bmod p:F(x)+F(y)+F(z)=6n\}$. It is directly computable by the cyclic triple convolution of the value histogram of $F$. At good $p\ge5$, $\delta_p=N_p/p^2$. At a bad $p\ge5$ the following table specifies $\Delta$, the number $b$ of singular residue classes at this target, and the unit multiplier $\eta$ for the quadratic character:
 
| condition | $\Delta$ | $b$ | $\eta$ |
|---|---:|---:|---:|
| $p\mid 1-27n^2$ | $1-27n^2$ | 1 | $-3$ |
| $p\mid 1-243n^2$ | $1-243n^2$ | 3 | $1$ |

The rows are disjoint for these primes. Write $k=v_p(\Delta)$ and $\chi_p$ for the Legendre symbol. Then
$$
\delta_p(n)=\frac{N_p(n)-b}{p^2}+\frac bp\,B,\quad
B=\begin{cases}
0,&k=1,\\
1+p^{-1}+(\chi_p(\eta\Delta/p^k)-1)p^{-k/2},&k\ge2\text{ even},\\
(1+p^{-1})(1-p^{-(k-1)/2}),&k\ge3\text{ odd}.
\end{cases}
$$
The smooth contribution $(N_p-b)/p^2$ is strictly positive by Section 1, whether the critical balls lift or not.

**Proof of the critical formula.** The critical centers have coordinates $a_i=\varepsilon_i\alpha$, where $\alpha^2=1/3$ and $\varepsilon_i=\pm1$. Their critical sum in the $F$-variables is $C=-(2/3)\alpha S$ with $S=\sum_i\varepsilon_i$. The target fixes the sign of $S\alpha$ modulo $p$. If $|S|=3$ there is a single center at that residue value; if $|S|=1$ there are three permutations. These centers exist already over $\mathbb Z_p$: the critical condition implies $3$ is a square in the residue field, and its roots lift. Here $\Delta=1-(6n/C)^2$. Since $6n+C$ is a unit at these primes, $\beta=6n-C$ has valuation $k$.

Write $x_i=a_i+pz_i$. The change $z_i\mapsto z_i\sqrt{1+p z_i/(3a_i)}$, with the square root congruent to 1, is a measure-preserving bijection: reduction is the identity and the derivative is a unit, so each digit lifts uniquely. The equation becomes $p^2Q(z)=\beta$ for the unimodular ternary form $Q=\sum_i3a_i z_i^2$. There is no solution in the ball for $k=1$. Otherwise the residue-ball weight $p^{-3}$ and the target rescaling $p^2$ give a factor $p^{-1}$ times the quadratic density at $\beta/p^2$. The unit character in the even-valuation formula is exactly the one in the table:
$$
-\det(Q)\frac{\beta}{p^k}\equiv\det(Q)\frac{C}{2}\frac{\Delta}{p^k}
=-(\varepsilon_1\varepsilon_2\varepsilon_3)S\frac{\Delta}{p^k}\pmod p .
$$

For completeness, the [unimodular ternary density](https://arxiv.org/abs/2002.04140) follows from the prime-field Gaussian quadratic count: for a unit target $t$, it is $1+\chi_p(-\det(Q)t)/p$. For a target divisible by $p$ the $p^2-1$ smooth zeros contribute $1-p^{-2}$. All remaining inputs are divisible by $p$, giving nothing if $v_p(t)=1$ and a factor $p^{-1}$ times the density at $t/p^2$ otherwise. Iterating gives the stated even and odd cases with $v_p(t)=k-2$.

## 3. From the good-prime pole to the actual product

Let $A=U_f^{\oplus2}\oplus V_n$ be the finite Picard representation minus the hyperplane from the previous result, with invariant dimension $\kappa$. For good primes,
$$
\delta_p=1+\operatorname{tr}(A(\mathrm{Frob}_p))/p+O(p^{-3/2}).
$$
All omitted primes now have explicit positive factors. Fix the splitting field of $A$. By [effective Chebotarev](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf), the mean-zero class function $\operatorname{tr}(A)-\kappa$ has prime sum $O_n(Xe^{-c_n\sqrt{\log X}})$ for sufficiently large $X$ (a fixed exceptional-zero term, if present, is smaller asymptotically). Partial summation gives ordinary convergence of $\sum_{p\ \mathrm{good}}(\operatorname{tr}(A(\mathrm{Frob}_p))-\kappa)/p$. Hence the normalized positive product $\prod_p\delta_p(1-1/p)^\kappa$ converges. Comparison by the same partial summation as $s\downarrow1$, with absolutely convergent quadratic remainders, identifies its value with $C_n$. Mertens' theorem supplies $(e^\gamma\log X)^\kappa$. This is for fixed $n$; no uniform count of integral triples is inferred.

## Replay and archive crossovers

Convolve the histogram of $F(x)$ three times modulo $p^j$ at $6n$ for all $n$, using $p=5,11,13$ and $j=2,3$. The resulting 3,968 counts included 1,256 cases with a singular residue. The singular contributions, per singular residue, are zero at both levels if $k=1$; otherwise they are $p^3$ at level two and $p^3[p^2+p\chi_p(\eta\Delta/p^2)]$ at level three, interpreting the symbol at zero as zero. Add the smooth count $(N_p-b)p^{2j-2}$. Every value matched, covering both signs and both discriminants. At $2,3$, convolve the histogram of $F(x)/6\bmod p^j$ over $x\bmod p^{j+1}$, through $j=7$. All 3,533 values matched the finite-level formulas.

* [July's block-gluing audit](https://github.com/eliottcassidy2000/math/commit/073b1e111191b915139c912e67f821d649a0b618) suggested proving existence of compatible local pieces before gluing them across primes.
* [September's local-to-global lane](https://github.com/eliottcassidy2000/math/commit/b0a9f5d672024893c2d25fd0dd6e6712aa496f96) suggested checking where the actual obstruction sits once congruence cover is complete.
* [March's Galois-orbit separation](https://github.com/eliottcassidy2000/math/commit/136932d530c2ed4f71373e92d296f221b77b9fcc) and the seminar's [raw Moore discrepancy sum](https://app.slack.com/archives/C0CR5PHT4LR/p1796933608114579) suggested removing the unstructured main part before combining the residual contributions. Here the exact smooth classes and the mean trace must each be separated before treating the critical contributions and prime-product convergence.
