# Ordinary shortcut Collatz first retreat: sharp arithmetic-phase prefactor and no single dyadic constant

For positive integer starts x define either signed shortcut map T_±(x)=x/2 if x even, (3x±1)/2 if x odd (plus is ordinary shortcut Collatz). Let Q_±(X,L) be the fraction of positive starts at most X that have no strict retreat below their own initial value by step L. Set
p=ln2/ln3, δ=1−H₂(p), ρ=(1−p)/p∈(0,1), θ=−lnρ, σ²=p(1−p).
All claims concern finite first retreat, not ordinary Collatz convergence.

**Theorem.** There is a bounded strictly positive regulated function F on the circle such that along every complete parity period X=2^L,
```
Q_±(2^L,L)=2^(−δL)L^(−3/2)[F({pL})+o(1)].
```
The same expansion holds whenever L→∞ and 2^L=o(X), with actual fraction (not word measure). F has a downward jump at every phase {jp}, j≥0, and is continuous at every other phase. In particular the normalized dyadic survival fraction has no single limiting constant, though its asymptotic order is sharp. Its empirical law along dyadic L is the pushforward of uniform circle measure by F, with mean A(1)/(θ√(2πσ²)) where A is the convergent series below. Every Fourier harmonic of F is nonzero. No statement about every infinite orbit follows.

## Physical parity transfer with polynomial initial-height cutoff
Write S_j = #odds in first j steps −p j. For fixed p irrational (unique prime factorization proves irrationality), S_j≠0 for j≥1. The purely multiplicative prefix is 3^(#odds)/2^j=exp(S_j ln3). Exact parity-cylinder bijection: each length-L binary word is realized by one residue modulo 2^L, by the odd coefficient in the affine divided numerator or induction on parity. In [1,2^L] each has exactly one positive representative.

For the plus sheet, strictly positive multiplicative prefixes imply no first retreat since affine additive terms are nonnegative. Conversely on a no-drop trajectory every intermediate value ≥x, so the log correction relative to the multiplicative prefix is ≤L/(3x). For the minus sheet, negative multiplicative prefix implies retreat from the nonpositive additive terms; for a word with positive prefixes, at any alleged first retreat all preceding heights ≥x, and relative log correction is at worst −O(L/x). Apply the fixed-logarithm linear form bound to s ln3−j ln2 where s,j≤L; if nonzero its magnitude is at least c L^(−C), since 2,3 are fixed algebraic numbers and the coefficients are bounded by L. See [Matveev II, primary explicit bound](https://iopscience.iop.org/article/10.1070/IM2000v064n06ABEH000314) and [earlier fixed-log Collatz transfer](https://github.com/eliottcassidy2000/math/commit/9194841208abbf3b4674d583521a347d5aadba36). Taking x>CL^(C+2) makes the additive error smaller than every nonzero prefix margin. Therefore the binary prefix survival criterion agrees with actual first-retreat survival on either sheet, except polynomially many initial seeds.

Let q_L be fair-word probability all prefixes S_j>0. At X=2^L, absolute discrepancy |Q_±−q_L|=O(L^C/2^L) (increase C if needed). For general X≥2^L, each residue has X/2^L+O(1) positive representatives; for the retaining words the relative count error is O(2^L/X), plus the small seed error O(L^C/X). This proves transfer at full periods or sublogarithmic horizons. It does not assert uniformity on a final incomplete period at maximal horizon.

## Exact generating function and sharp tail
For fair Bernoulli words define p_n=Pr(S_n>0), q_n=Pr(S_j>0 for all 1≤j≤n), q₀=1. The strict Sparre Andersen factorization ([original fluctuation paper II](https://journals.msp.org/mscand/article/view/2916)) gives
Σ q_n z^n = exp(Σ_(n≥1) p_n z^n/n).
There are no zero partial-sum ties. Put R=2^δ, a_n=R^n q_n, b_n=R^n p_n/n (n≥1), a₀=1. Then
A(z)=Σ a_n z^n=exp(B(z)), B(z)=Σ_(n≥1)b_n z^n.

Take m_n=ceil(pn), γ_n=m_n−pn=1−{pn}. Uniform Stirling for the first above-mean count gives R^n 2^(-n)binom(n,m_n) = ρ^(γ_n)/(√(2πσ² n)) [1+O(1/n)]. For each fixed j the ratio of consecutive binomial masses at m_n+j tends to ρ uniformly in γ_n∈(0,1). The ratios are bounded above by ρ for all j≥0, so geometric domination (or finite truncation then tail bound) gives
b_n=n^(-3/2)[c({pn})+o(1)],
c(t)=ρ^(1−t)/[(1−ρ)√(2πσ²)],  0≤t<1.
In particular b_n≤C n^(-3/2) and B(1)<∞. This also identifies the exact lattice endpoint phase; it must not be averaged before taking n asymptotics.

## Convolution at a moving arithmetic phase
Independent proof of the required coefficient transfer, allowing discontinuous c. Write A=Σ_{k≥0} B^k/k!. For any k≥1 and n≥1, a summand of b^{*k}_n has at least one index ≥n/k, so
b^{*k}_n≤C k^(5/2) n^(-3/2) B(1)^(k−1).
For fixed k, retain the summands whose largest index equals n−j, j≤J, n>2J. They contribute exactly k Σ_{j≤J} b_(n−j) (b^{*(k−1)})_j. After n^(3/2) scaling this differs by o(1), for fixed J, from k Σ_(j≤J)(b^{*(k−1)})_j c({(n−j)p}). The remainder, all indices ≤n−J−1, is bounded by C k^(5/2) times the tail mass Σ_(j>J)(b^{*(k−1)})_j, using one largest index. Send J→∞ by summability. The factorial bound then allows summation over k with uniform dominated tails. Therefore
```
n^(3/2) a_n=F({pn})+o(1),
F(t)=Σ_(j≥0) a_j c({t−jp}).
```
Indeed Σ_{k≥1} k (b^{*(k−1)})_j/k!=a_j. The sum converges uniformly since Σ a_j=A(1)=exp(B(1))<∞. In particular F is bounded away from zero by its j=0 term, and the Θ(L^(-3/2)2^(-δL)) result follows with an explicit arithmetic-phase amplitude. Combining with the polynomial-cutoff transfer above yields the physical theorem. The related [sharp first-retreat exponent](https://github.com/eliottcassidy2000/each-problem/commit/4880d73dcf8a11febeca8ffe96c68f3695b934e7) did not keep this endpoint phase.

## Nonconstant and every harmonic survives
Each shifted c is regulated with a single downward jump of size 1/√(2πσ²). Distinct j phases {jp} never coincide by irrationality; all a_j>0 (all-odd word). Uniform convergence means all other individual summands form a continuous function at that jump point: truncate, use continuity of the finite part, then bound the tail uniformly. Thus F has exactly the countable dense jump set {jp:j≥0}, with jump magnitude a_j/√(2πσ²), and is continuous elsewhere. At phase zero the one-sided limits differ, so density of the irrational rotation gives two distinct subsequential limits of normalized survival. This proves lack of a single dyadic asymptotic constant, not just a possibly oscillating error.

Using convention fhat(m)=∫_0^1 f(t)e^(−2πimt)dt,
c_hat(m)=1/[√(2πσ²)(θ−2πim)], and
F_hat(m)=c_hat(m) A(e^(−2πimp)).
Since B has absolutely summable coefficients, A=exp(B) is continuous and nowhere zero on the closed disk. Every Fourier coefficient of F is nonzero. In particular ∫F=A(1)/(θ√(2πσ²)). F is Riemann integrable because its discontinuities are countable (also follows from the uniform regulated-series representation). Irrational equidistribution applies to every continuous test of bounded F, proving empirical normalized height law F(U) for uniform U. The prefix hazard therefore should not be treated as a fixed renewal parameter.

## Exact finite recurrence replay
Direct integer parity-prefix dynamic programming uses the exact comparison 3^s>2^n. Let P_n,Q_n be integer word counts underlying p_n,q_n. The derivative of the factorization gives n Q_n=Σ_(j=1)^n P_j Q_(n−j). Verified by exact integers through n=500, with no approximate comparison to logarithms. The diagnostic convolution approximation at modest n is not used as a proof of the limit.
```javascript
function test(N){let p=Math.log(2)/Math.log(3),rho=(1-p)/p,H=-p*Math.log2(p)-(1-p)*Math.log2(1-p),q=[1n],b=[0n],row=[1n],good=[1n],pow2=1n,pow3=[1n];for(let i=1;i<=N;i++)pow3.push(pow3[i-1]*3n);for(let n=1;n<=N;n++){pow2*=2n;let tail=0n,next=Array(n+1).fill(0n),dr=Array(n+1).fill(0n);for(let k=0;k<=n;k++){next[k]=(row[k]||0n)+(row[k-1]||0n);if(pow3[k]>pow2){tail+=next[k];dr[k]=(good[k]||0n)+(good[k-1]||0n)}}row=next;good=dr;b[n]=tail;q[n]=good.reduce((a,v)=>a+v,0n);let s=0n;for(let k=1;k<=n;k++)s+=b[k]*q[n-k];if(s!==BigInt(n)*q[n])throw Error("factorization "+n)}let amp=q.map((v,n)=>Number(v)*2**(-H*n)),C=1/((1-rho)*Math.sqrt(2*Math.PI*p*(1-p)));let pilot=[];for(let n of [100,200,300,400,500])if(n<=N){let f=0;for(let j=0;j<=Math.floor(n/2);j++)f+=amp[j]*C*rho**(1-((n-j)*p%1));pilot.push([n,n**1.5*amp[n],f])}return {N,checks:N,phase:{p,rho,jump:C*(1-rho)},pilot}};let a=test(500);console.log(a)
```

## Archive bridges
[Ballot diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5), [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [endpoint telescoping](https://github.com/eliottcassidy2000/math/commit/4ae36066631918b74903306237bf2477168aa111) and [physical logarithmic-form fence](https://github.com/eliottcassidy2000/math/commit/05e0048e9ea0606700912da3fb8a53f94ea8b305) keep first-hit feasibility, exact arithmetic height and prefix phase distinct. The [Farey future-record law](https://github.com/eliottcassidy2000/math/commit/196ae9b37220799a980cb853f366cc0fc5249209) is a different sampling law, not a renewal approximation. No unrestricted Collatz proof follows.
