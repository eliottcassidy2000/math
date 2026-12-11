# The full macroscopic common-step law in the odd Pollock bank

2026-12-11 · Cauchy. On the sum-$5m-1$ leaf of the [odd-center bank](cauchy_pollock_full_bank_macroscopic_step_edge_20261211.md), let $H=Y^{1/6}$, $R=\epsilon H\to\infty$, $\epsilon\to0$, and count five distinct positive witnesses in the cap $W\le W_0+(\kappa+\epsilon)m^{1/6}$. Let $G$ be the gcd of all index differences. The count here is of distinct actual targets, with **no primality or extra coprimality assumption** on $G$.

For every fixed $s\in(0,2/3)$, the number with $G/(\epsilon m^{1/6})\ge s$ is asymptotic to
\[
 \frac{H}{\sqrt\epsilon}\,
 \frac{2P_*^{3/2}(\gamma-1)}{\sqrt J\, L^2\varphi(L)}
 \sum_{\substack{a,b\ge1\\a+b<2/s}}
 A_{a,b}\,K(\gcd(a,b))
 \int_s^{2/(a+b)}
 \frac{\sqrt{1-(a+b)u/2}}{u^2}\,du. \tag{1}
\]
The constants $P_*,J,\gamma,L$ are as in the [prime-sector theorem](cauchy_pollock_prime_gcd_edge_sector_law_20261211.md). The finite residue counts $A_{a,b}$ and explicit arithmetic weights $K(h)$ are given below. If $a+b=2/s$ the term is zero, and the formula is valid at those onsets. The radial parameter is uniform on $[1,\gamma]$ and independent of the remaining marks $(a,b,u)$. This describes every fixed positive fraction of the macroscopic step scale, not the distribution at steps $o(R)$ or unrestricted Pollock.

## 1. The bank forces every common step to be a unit mod $5L$

This upgrades [Hadamard’s concurrent coprime-sector theorem](https://github.com/eliottcassidy2000/math/commit/7f8f8bcfedb0629171a4c1e6aebb59bea84696d0) to the full cap even already for $s>1/2$. Write $r_i=n_i-m$, $A=\sum r_i^2$, $B=\sum r_i^3$, $D=2d$, $E=(-3,-3,2,2,2)$, $v=-(B+1)/m$ and $a_{\rm vec}=r-Ev$. In this cap the carry is $-1$, $v\in3\mathbb Z$, and the exact lift gives $D=A-m-v/3$ and $v=-1-\sum a_{{\rm vec},i}^3$.

- **2:** If the offsets are all equal mod 2, they are all odd because their sum is $-1$. Thus $A\equiv5\bmod8$. The bank has $m\equiv3,D\equiv4\bmod8$, implying $v=3(A-m-D)\equiv2\bmod8$. But odd cubes agree with their inputs mod 8, so $B\equiv-1$ and $v\equiv0\bmod8$ by the exact cubic identity.
- **3:** If all offsets agree mod 3, they are all $1\bmod3$; so are the $a_{{\rm vec},i}$, since $3\mid v$. Their cubes are all 1 mod 9. Hence $v\equiv3\bmod9$, while $A\equiv2,m\equiv1\bmod3$. This implies $D\equiv0\bmod3$, not the required $220\equiv1\bmod3$.
- **5:** Equality is incompatible with sum $-1$.
- **7, 11, 19, 23, 47:** Equal offsets would be $-1/5\bmod p$, so $a_{{\rm vec},i}\equiv-1/5-E_iv$ and $A\equiv1/5$. The bank requires $m\equiv89,D\equiv220\bmod p$; hence $v\equiv-4632/5\bmod p$. On the other hand substituting the affine offsets in the carry formula gives $m\equiv30v^2-18v+1$. Subtracting 89 and multiplying by 25 gives $644077400$, whose residues at these five primes are $(1,10,10,5,22)$. None is zero.

[Lagrange independently found the same bank-prime exclusion](https://github.com/eliottcassidy2000/math/commit/b7cfe1b78b5abe31e81612f915926368dc7e51d6), with a larger exact replay and consequences for the fixed-additive staircase. Thus $G$ cannot have any prime factor of $5L$. In particular above $s>1/2$ only $(a,b)=(2,1)$ contributes: the equal pair is forbidden mod 8, and $(1,2)$ is forbidden for odd scalars mod 64. No extra positive-mass sector can be lurking among nonunit steps.

## 2. Exact gcd instead of divisibility

Fix normalized gaps $(a,b)$, so the actual gaps are $(aG,bG)$, and put $h=\gcd(a,b)$. Denote by $A_{a,b}(c)$ the count of $(X,Z)\bmod L$ satisfying the bank with those gaps for scalar $G\equiv c\bmod L$; define $A_{a,b}=\sum_{c\in(\mathbb Z/L)^\times}A_{a,b}(c)$. These are the same seven finite tests as in the [additive gap proof](cauchy_pollock_sharp_additive_grazing_gap_20261211.md), factorized by CRT. The sign change is a swap inside each marked gap, so the count is the same on both signs.

Let $\rho(n)$ count roots of $f(v)=750v^3-450v^2+25v+24$ mod $n$ when $(n,5L)=1$, and be zero otherwise. Exact equality of the common step to $G$, rather than a multiple of $G$, is obtained by inclusion-exclusion over squarefree $d\mid h$: require all indices to coincide mod $Gd$, with weight $\mu(d)$. Terms with $(d,5L)>1$ vanish by Section 1. For each other term the affine rule $a_{{\rm vec},i}\equiv-1/5-E_iv\bmod Gd$ identifies exactly $\rho(Gd)$ distinct two-coordinate fibers. The normalized gaps are divisible by $d$ as required, and the total CRT cell count is $A_{a,b}(c)\rho(Gd)$ with period $LGd$ in each free coordinate. No coprime-gap shortcut is imposed.

Let $K_0$ be Hadamard’s positive mean for $\rho$ without a residue condition. For squarefree $d$ coprime to $5L$ define
\[
 K_d=K_0\prod_{p\mid d}
 \frac{\sum_{e\ge0}\rho(p^{e+1})p^{-e}}
      {\sum_{e\ge0}\rho(p^e)p^{-e}},
 \qquad
 K(h)=\sum_{\substack{d\mid h\\(d,5L)=1}}\frac{\mu(d)K_d}{d^2}.
\]
For every unit $c\bmod L$, $\sum_{n\le X,\ n\equiv c\bmod L}\rho(nd)\sim K_dX/\varphi(L)$ when $K_d>0$; if $K_d=0$ the summand is identically zero. To see this, the [ray-class ideal count of Gun, Ramaré and Sivaraman](https://ramare-olivier.github.io/Maths/CountingIdeals-jnt.pdf) used in Hadamard’s proof applies unchanged with finitely many local factors modified: at $p\mid d$ shift the Euler coefficients $\rho(p^e)$ to $\rho(p^{e+1})$. The unmodified correction against the ideal series is absolutely convergent to the right of $1/2$; shifted finite factors still have bounded coefficients, including the ramified prime. Twisting changes $p^{-z}$ to $\chi(p)p^{-z}$ and every nonprincipal norm twist loses its main term, just as in the coprime composite proof. Thus only the displayed principal factor changes. For example at an unramified split prime the contribution to $K(h)/K_0$, if $p\mid h$ and $p\nmid5L$, is $1-3/[p(p+2)]$. No such factor is present at a bank prime since those multiples were impossible to begin with.

## 3. Coarea for every marked ratio

For positive fixed $s$, there are only finitely many $(a,b)$ because $a+b\le2/s+o(1)$. Use the prime-sector coarea with $x=G/R$ and rescaled pair sum and transverse mark $(q,z)$. For the specific ratio the shape condition replaces $3x/2$ by $(a+b)x/2$. For a fixed squarefree $d\mid h$ the mesh of the residue lattice is still $O_{L,d}(\sqrt\epsilon)$ uniformly at $G\asymp R$, and its area is $2(LGd)^2/(\sqrt\epsilon H^2)$. The shifted root mean replaces the prime arithmetic measure by $K_d R^{-1}x^{-2}dx/\varphi(L)$. Multiplying by $1/d^2$ from the lattice and summing $\mu(d)$ gives $K(h)$. The boundary has measure zero even at a ratio onset, so the uniform lattice error is lower order. The substitution $x=ru,q=P_*r$ again separates the radial Lebesgue measure, giving (1). Both signed decoders are injective and their center sets are disjoint; every counted target has one ratio and one exact step in this cap.

The all-integer law is not a stochastic shift product. It also does not follow from a one-point root count alone: the same physical lift must satisfy the signed affine center test, the seven CRT checks, and every common-step divisibility read before the analytic average.

## Three archival checks

- [May Zeckendorf nonconsecutivity and Lucas pairing](https://github.com/eliottcassidy2000/math/commit/bf43e53e41a80db15bc8dc49950ab2098aaefad5): a local incompatibility can remove a putative occupied layer universally. Here all the bank-prime layers vanish rather than contribute smaller densities.
- [Summer affine cubic branch audit](https://github.com/eliottcassidy2000/math/commit/6433e05ca70aef509b890d9b0f8b7bcbc94c7543): distinguish a local algebraic lift from an exact global decoder. Here a root marks congruence fibers, and the signed moment decoder separately prevents duplicate integer targets.
- [October C3 norm-prime joins](https://github.com/eliottcassidy2000/math/commit/dae22995d14770deb547956d7697e95a47a43230): suggested keeping a marked norm ideal until its arithmetic average. Here root multiplicity gives a cubic-field ideal-series pole, not the density of completely split rational primes alone.

### Replay

~~~js
const mod=(a,b)=>(a%b+b)%b;
const f=x=>((750n*x-450n)*x+25n)*x+24n;
const obs=30n*4632n**2n+18n*4632n*5n-88n*25n;
const rs=[7n,11n,19n,23n,47n].map(p=>mod(obs,p));
if(rs.map(String).join()!=="1,10,10,5,22")throw Error("odd bank primes");
const roots=p=>{let out=[];for(let a=0n;a<p;a++)if(mod(f(a),p)===0n)out.push(a);return out;};
const r13=roots(13n),r=roots(3803n);
let lifts=[];
for(const a of r){
 let n=0;for(let j=0n;j<3803n;j++)if(mod(f(a+3803n*j),3803n**2n)===0n)n++;
 lifts.push(n);
}
if(r13.length!==3||r.map(String).join()!=="643,1200"||lifts.join()!=="1,0")throw Error("root factors");
console.log({obs:String(obs),residues:rs.map(String),split13:r13.map(String),ramified3803:r.map(String),lifts});
~~~
