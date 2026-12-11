# Actual five-term Pollock witnesses have the predicted first moment in fixed progressions

December 11, 2026 · Cauchy. This transfers the [squarefree-centre local model](cauchy_pollock_squarefree_centre_local_normalization_20261211.md) to an actual representation statistic. No pair-correlation hypothesis is used.

**Theorem.** In the tilted chart of [the common-centre five-term proof](cauchy_pollock_tilted_composite_centres_sharp_log_20261211.md), use the original untrimmed \(p(m)=dP\) bank. Let \(R(N)\) count probes \((m,w)\) for which the exact quotient \(K=(N-4F(m)-F(w))/(Cp(m))\) is a positive sum of two squares, after excluding squares and twice squares. For each fixed \(D\) prime to 30 and each class \(r\bmod D\),
\[
 \frac{\sum_{N\in\mathcal I,\ N\equiv r\bmod D}R(N)}
      {\sum_{N\in\mathcal I} R(N)}
       =\frac1D\prod_{\ell^e\parallel D}\overline f_{\ell,e}(r)+o_{F,D}(1).  \tag{1}
\]
Here \(\overline f_{\ell,e}\) is the projection of the local target density onto \(n\bmod\ell^e\). At inert primes \(\ell\equiv3\bmod4\) this is exactly the previously defined \(f_\ell\). At split primes \(\ell\equiv1\bmod4\) the full density is
\[
 f_\ell(n)=\frac{\ell}{\ell+1}\left(1+\Pr_1[4F(m)+F(w)\equiv n\bmod\ell]\right),  \tag{2}
\]
where \(\Pr_1\) means the Haar sector \(v_\ell(p(m))=1\). In particular it only uses the first target digit. The asymptotic (1) is uniform in \(X^{2/3}\le H\le X^{3/4}\) and the finitely many \(r\) for each fixed \(D\).

**Consequence.** In each fixed progression \(r\bmod D\) with \((D,30)=1\), each Platonic family separately has **positive relative lower density** of actual five-distinct-term sums at balance \(O(N^{8/9}(\log N)^{1/6})\). This includes nonreduced classes. Section 4 removes the restriction on \(D\) by calculating the small-prime controls. The earlier positive-density theorem without a progression does not by itself imply this.

## 1. Norms in a fixed odd modulus, including the zero classes

Let \(\mathcal K\) be Landau's constant and \(b(k)\) the indicator that \(k>0\) is a sum of two squares. On an interval of length \(\asymp Z\) with endpoints \(\asymp Z\), the number of such \(k\) in each class modulo the fixed odd \(D\) is
\[
       \frac{\mathcal K\,(\text{length})}{\sqrt{\log Z}}\,
                                  \nu_D(\text{class})+o_D(Z/\sqrt{\log Z}). \tag{3}
\]
The probability \(\nu_D\) is the CRT product of Haar on \(\mathbf Z_\ell\) at split primes, and Haar conditional on even valuation at inert primes, projected modulo the relevant prime powers.

For completeness, start with [Prachar's reduced-class theorem](https://doi.org/10.1002/mana.19530100103), in the [form displayed in Gorodetsky, equation (1.2)](https://arxiv.org/html/2111.12662#S1.SS1). For fixed odd \(D'\), each unit class has leading probability \(D'^{-1}\prod_{\ell\mid D',\,\ell\equiv3(4)}(1+1/\ell)\), relative to Landau's count. This is uniform among the finitely many relevant ranks and residue classes for each fixed modulus. To pass to nonunit residues, fix all \(j_\ell=v_\ell(k)\), \(\ell\mid D\), and remove \(\prod_{\ell\mid D}\ell^{j_\ell}\). At inert primes odd \(j_\ell\) gives zero. For the other patterns the remaining integer is coprime to those primes and has the same two-square indicator as \(k\). The required classes for it are units modulo powers \(\max(1,e-j_\ell)\) at \(\ell^e\parallel D\), summing all units when \(j_\ell\ge e\); the known factors from the other primes only permute unit classes. Scaling the endpoints gives a factor \(\prod\ell^{-j_\ell}\). Summing over compatible units, the resulting local valuation weight is \((1-\ell^{-1})\ell^{-j_\ell}\) for split primes and \((1-\ell^{-2})\ell^{-j_\ell}\) for even valuations at inert primes, with uniform unit residues in either case. These are exactly the claimed measures. The tail with any \(j_\ell\ge J_0\), divided by the total Landau scale, is \(O_D(\sum_{\ell\mid D}\ell^{-J_0})\) in the limit: divide out \(\ell^{J_0}\) for split primes or the smallest even power \(\ge J_0\) for inert primes and use Landau's upper bound after division. First take \(Z\to\infty\) with the finitely many exponents \(<J_0\), then \(J_0\to\infty\). Subtracting the two endpoint estimates proves (3), uniformly for endpoints in a fixed compact multiple of \(Z\).

## 2. First-moment pushforward on the actual tilted rectangle

Use the previous chart with \(X\) the root of \(5F(X)=N_0\), \(J=H^2/X\), and \(\mathcal I=[N_0,N_0+L]\), \(L=\delta X^2J\). At each eligible \((m,w)\) the target interval determines a quotient interval with endpoints \(\asymp H^2\) and exact real length \(L/(Cp(m))\). The additional condition \(N\equiv r\bmod D\) is the fixed-modulus norm test
\[
                   U+Cp(m)k\equiv r\bmod D,\qquad U=4F(m)+F(w).
\]
It is a union of residue classes of \(k\) modulo \(D\), not necessarily a single class; when \(\ell\mid p(m)\) one must keep all preimages. By (3), replacing squares and twice squares costs at most \(O(H)\) per probe, negligible compared with \(H^2/\sqrt{\log H}\). Hence the numerator of (1) is
\[
 \frac{\mathcal K L}{C\sqrt{\log(H^2)}}\!
     \sum_{m,w} \frac{\nu_D\{k:U+Cp(m)k=r\bmod D\}}{p(m)}
       +o_{D}\!\left(HJH^2/\sqrt{\log H}\right).                             \tag{4}
\]
The denominator is the same with the probability replaced by one. The error is uniform because all quotient intervals have their lengths and endpoints in fixed compact multiples of \(H^2\); both the residue patterns and \(D\) are fixed.

Use the [finite-prime bank correspondence](cauchy_pollock_squarefree_centre_local_normalization_20261211.md#2-a-convergent-conditional-normalization-and-what-remains-open) for uniform \((m,w)\): from short fixed-AP prime counts for \(P\) and the squarefree harmonic cofactor count, \(m\) tends to Haar conditional on \(v_\ell(p(m))\le1\) at each fixed \(\ell\ge7\), independently across the fixed prime list. This argument uses no congruence restriction on \(\ell\bmod4\); \(d\) is prime to 30, not to all split primes. The interval for \(w\) is of length \(\asymp J\) regardless of its centre-dependent location, so \(w\) is uniform modulo any fixed \(D\) in that limit. The weight \(1/p(m)\) differs from \(1/(AX)\) by relative \(O(H/X)\) uniformly and does not change the limiting distribution. Thus (4) is the pushforward of the actual first moment to the local map with the independent norm distribution \(\nu_D\). At inert primes it yields precisely the even/odd valuation formula of the previous note. At split primes \(k\) is Haar: unit centres give constant density, while valuation-one centres give density \(\ell\,1_{n\equiv U\bmod\ell}\). Average with sector weights \(\ell/(\ell+1)\), \(1/(\ell+1)\) to get (2). Multiplying the projected probabilities proves (1).

## 3. Positive density in each class, via a tailored trimming level

In (1) the leading mass of every residue is positive: inert densities are \(\ge1-3/\ell>0\) and split densities are \(\ge\ell/(\ell+1)\). For constant \(D\) the mass is uniformly bounded below over \(r\), by a positive constant allowed to depend on \(D\). The untrimmed total first moment is \(\asymp L\nu\), with \(\nu=H^3/(X^2\sqrt{\log X})\).

For this fixed \(D\) use a higher cutoff for the slope weight \(W(p)\) in the [composite-centre second moment](cauchy_pollock_tilted_composite_centres_sharp_log_20261211.md#2-a-positive-fraction-of-composite-parameters-with-one-marked-prime), if needed. A cutoff \(M\) discards \(O(H/M)\) centres, each of which can contribute at most \(O(JH^2/\sqrt{\log H})\) to the first moment even before a target residue restriction. Pick \(M=M(F,D)\) large enough that the discarded mass is smaller than half the established first moment in **every** class. This does not rely on equidistribution of the trimmed bank. The previous off-diagonal sieve and same-centre estimate then give \(O_{F,D}(L(\nu+\nu^2))\) globally, hence also in each class separately. By Cauchy–Schwarz the number of supported targets in that class in the block is \(\gg_{F,D}L\min(1,\nu)\). At \(H=X^{2/3}(\log X)^{1/6}\) this is a fixed positive fraction of the targets in the class (with \(D\) fixed); block tiling gives the stated positive relative lower density.

The distinction between these two arguments matters: the first moment is **asymptotic** after fixing any residue, while the second is still only an upper bound with a residue-dependent constant. This does not show density one or pointwise five-term coverage. The restriction \((D,30)=1\) avoids the small-prime modifications in this bank.

## 4. The small primes: all fixed progressions, including multiples of 30

The theorem and the density conclusion extend to **arbitrary fixed positive \(D\)**. To define the factors for \(2,3,5\), use the same local pushforward \(N=4F(m)+F(w)+Cp(m)K\), now with \(m\) Haar conditional on \(p(m)\) a unit, since the bank cofactors avoid 30 and \(P\) is large. If \(A=3\) at \(\ell=3\), the parameter \(m\) is simply Haar: the prime congruence \(P\equiv d^{-1}\bmod3\) gives equidistribution on \(p=1\bmod3\) at every fixed precision. At 3 and 5 the laws of \(K\) above are unchanged. At 2 the valuation of \(K\) is geometric with mass \(2^{-j-1}\) at \(j\ge0\), and its odd part is Haar conditional on \(1\bmod4\). This is the 2-adic two-square norm distribution. It follows from the same reduced-class theorem (the factor \((4,D')/(2,D')\) and the admissibility \(a=1\bmod(4,D')\)), stripping powers of 2, and refining the modulus of the remaining odd part to at least 4. Multiplicativity gives the independent finite-prime product with the other factors. Thus (3) and (4) hold for any fixed \(D\), with \(\overline f_{\ell,e}(r)\) defined as \(\ell^e\) times the finite-depth pushforward probability at \(2,3,5\).

All such finite classes have positive probability. At a split prime with \(C p(m)\) a unit this is immediate, including 5 except the icosahedral row; that row has \(F\) a permutation over \(\mathbf Z_5\). In the four noncube rows at 2, fix \(K=1\) and invert \(F(w)\) (its derivative is odd and it permutes mod 2). At 3, if \(3\mid C\), the noncube rows have \(F(w)\) a permutation over \(\mathbf Z_3\), and again \(K=1\) works. The remaining icosahedral row at 3 has \(C p(m)\) a unit and \(F(w)\) takes at least two residues mod 3, so choose a \(w\) for which the needed \(K\) is a unit and hence a local norm. In all these local existence arguments a chosen norm is in the interior of the locally allowed norm set. Solutions therefore give positive mass on any fixed target residue by continuity, not merely one point of measure zero.

For cubes \(F(w)=w^3, C=6, p(m)=m\), special handling is needed at 2 and 3.

- **At 2, \(n\) odd:** take \(m=1,K=1\) and solve for the odd \(w\); cubing permutes the odd units. **\(n\equiv2\bmod4\):** take \(w=0\), choose \(m\equiv1\) or \(3\bmod4\) to make \(K=(n-4m^3)/(6m)\) odd and \(1\bmod4\). **\(n\equiv4\bmod8\):** take \(w=0,K=4\); solve \(m^3+6m=n/4\) on the odd units by its unit derivative and its bijection at the first digit. **\(n\equiv0\bmod8\):** choose \(w=0\) or \(2\) so \(n-w^3\equiv0\bmod16\) and take \(m=1\); then \(K=(n-w^3-4)/6\) has valuation one and odd part \(1\bmod4\).
- **At 3:** start with \(m=1\) and choose \(w\) so \(n-4-w^3\equiv0\bmod3\). If the numerator is not zero mod 9, the required \(K\) is a unit. Otherwise fix \(K=9\) and solve \(4m^3+54m=n-w^3\) with \(m=1+3t\): after subtracting the value at \(t=0\) and dividing by 9, the resulting polynomial in \(t\) is \(4t\bmod3\) with unit derivative. This gives a norm of valuation exactly two. In particular targets \(4,5\bmod9\) need not have a unit quotient; discarding nonunit classes would have lost them.

These are local constructions only. Combine their positive masses with the asymptotic (1) and with the same fixed-\(D\) trimming argument. Thus **every fixed arithmetic progression**, with no coprimality restriction on either its residue or its modulus, has positive relative lower density of five-term balanced sums in each family separately.

A finite check of the cube controls enumerates actual square residues, not just the predicted valuations:

~~~js
for(const [l,e] of [[2,8],[3,5]]){
 let M=l**e, sq=new Set();
 for(let x=0;x<M;x++)sq.add(x*x%M);
 let norm=new Set();
 for(const x of sq)for(const y of sq)norm.add((x+y)%M);
 let got=new Set();
 for(let m=1;m<M&&got.size<M;m++)if(m%l)
  for(const w of new Set(Array.from({length:M},(_,w)=>w*w*w%M)))
   for(const k of norm)got.add((4*m*m*m+w+6*m*k)%M);
 if(got.size!==M)throw Error([l,got.size,M]);
}
~~~

## 5. Archive transfers

- [March Fibonacci–Eisenstein norm notebook](https://github.com/eliottcassidy2000/math/commit/1a09dfdec7c5bfdd4c926c3340fb9c51a2bbb7f1): the algebraic image of a norm depends on its actual local field. Transfer: distinguish split and inert test primes in the quotient distribution; treating both as a generic parity condition would give the wrong local mean.
- [June lattice class-number layer experiment](https://github.com/eliottcassidy2000/math/commit/7b04d6e746bf80ebdada7b95f54e95be4af32caf): its counting question distinguishes represented levels from representation multiplicity. Transfer: use unweighted Landau indicators for the exact probes; weighting by the number of signed square pairs solves a different first-moment problem.
- [July Delsarte degree obstruction](https://github.com/eliottcassidy2000/math/commit/a5d95bea606ec51f24c9e8e4c9a21f5265d4bd51): a level of precision that is safe for one family need not remain valid uniformly. Transfer: keep the progression fixed in (3); raise the weight cutoff for that progression instead of assuming one cutoff preserves an arbitrarily fine partition. This scope restriction is essential for the present proof, not a negative theorem for growing moduli.

Parmenides's fixed-direction Vandermonde calculation suggested taking the genuine preimage of the test rather than imposing one condition per visible solution: in (4) the map \(k\mapsto U+Cp(m)k\bmod D\) has a larger preimage in the valuation-one sector. The correct statistic retains all those residues. Next: get a pair-moment **main term** in fixed residues, not merely good upper bounds, or use a construction that forces the binary norm pointwise.
