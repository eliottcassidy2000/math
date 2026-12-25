# Two tied maximal exchange sites: all periods excluded

Completes the two-site case of [Heraclitus's prime-power and large-composite theorem](https://github.com/eliottcassidy2000/each-problem/commit/03eee2aea56fc7f5dab96901255fad489773f98a), using [the phase numerator](https://github.com/eliottcassidy2000/math/commit/51a62807835d0593e3e8c665ceee7f107cace1c4) and [Ramanujan's maximal-clock primitive bank](https://github.com/eliottcassidy2000/each-problem/commit/89be07e0d61a29f88b446ccee8b81cbd7e06e7a6).

**Theorem.** In the disjoint adjacent-swap construction with \(X=2^L>3^H=Y\), \(H\ge1\), suppose a divisibility-maximal period \(t\ge2\) occurs at exactly two marked sites. Then its primitive denominator bank cannot cancel completely, for **every** period \(t\), both orientations and all phases. Therefore these words do not give ordinary positive integer Collatz cycles. The case of three or more sites sharing every maximal period is not asserted.

Write \(P_t\) for the product of full prime powers whose primes have order \(t\) for \(X/Y\). As in the cited proof, complete cancellation forces
\[
 (X/Y)^a(2^u/3^v)\equiv \sigma\pmod{P_t},
 \qquad \sigma\in\{1,-1\},
\]
where \(1\le u\le L-2\) and \(0\le v\le H-1\) are the differences of the marked positions and their suffix odd counts, respectively. Sign and which site goes first are absorbed in \(a,\sigma\). For even \(t\), the half-period is \(-1\) modulo \(P_t\): mod each primitive odd prime it is \(-1\), and since its square is one modulo the corresponding full prime power, the same holds modulo that prime power. Set \(M=t/2\) for even \(t\) and \(M=t\) otherwise.

## Proportional offsets: two named cyclotomic orders

Let \(g=\gcd(L,H)\), \(L_0=L/g\), \(H_0=H/g\), and \(Z=2^{L_0}/3^{H_0}\). If \(Hu=Lv\), then \(u=jL_0,v=jH_0\) with \(1\le j<g\). The relation becomes \(Z^{ga+j}\equiv\sigma\pmod{P_t}\).

By [Bang–Zsigmondy](https://doi.org/10.1007/BF01692444), choose a prime of exact order \(gt\) for \(Z\). The base \(2^{L_0}>3^{H_0}\ge3\) is coprime, its sum is odd, and the exceptional pair \((2,1)\) is impossible. This prime has order \(t\) for \(Z^g=X/Y\), so lies in \(P_t\). The positive sign is impossible because \(ga+j\) is not divisible by \(g\). For the negative sign, \(ga+j\equiv gt/2\bmod gt\) is required, forcing \(t\) odd, \(g\) even and \(j=g/2\) on reduction modulo \(g\). Now a second primitive prime of order \(gt/2\) for \(Z\) exists by the same theorem. Its order for \(Z^g\) is also \(t\), since \(t\) is odd. At that prime \(Z^{ga+j}=1\), contradicting the sign required there. This settles proportional offsets at all periods.

## Nonproportional offsets: shorter phase modulus and a finite universal cutoff

For \(Hu\ne Lv\), choose \(k\ge1\) and centered \(r\equiv ka\bmod M\). Raising the relation to the \(k\)th power and using the half-period sign if needed shows \(P_t\) divides a binomial of size at most
\[
 X^{|r|}(2^{uk}+3^{vk})<X^{k+|r|}.
\]
Here \(2^u\le X/4,\ 3^v\le Y/3\); the binomial is nonzero, since equality of the monomials gives \(uk=\pm Lr,\ vk=\pm Hr\) with consistent sign, implying proportionality.

For a uniform lower bound, put \(z=Y/X\). If \(z\le2/5\), each factor \(|1-z\zeta|\) for primitive \(\zeta\) is at least \(3/5\). If \(z\ge2/5\), use \(|1-z\zeta|^2\ge z|1-\zeta|^2\) and \(\Phi_t(1)\ge1\) after multiplication. Consequently \(\Phi_t(X,Y)\ge(3X/5)^{\varphi(t)}\). The only loss in its primitive bank is at most the largest prime \(p_*\mid t\) (once), by the cyclotomic/LTE calculation in the cited maximal-clock proof. Since \(X\ge16\) and \((3/5)^{16}>16^{-3}\),
\[
 P_t>X^{(13/16)\varphi(t)}/p_* .
\]

Pigeonhole \(0,a,\ldots,\lceil\sqrt M\rceil a\) into \(\lceil\sqrt M\rceil\) residue bins to get \(k+|r|\le2\lceil\sqrt M\rceil-1<2\sqrt t+1\) (a weak inequality suffices at square values). For \(t\ge1024\) the bound \(\varphi(t)>t^{3/4}/2\) follows prime by prime: \(p-1\ge p^{3/4}\) for \(p\ge5\), and the losses from 2 and 3 multiply to \(2/6^{3/4}>1/2\). Thus \((13/16)\varphi(t)>(9/4)\sqrt t\); also \(\log_X p_*\le\log_{16}t\le(5/64)\sqrt t\), since the ratio decreases from \(t=1024\). This is more than enough to make the binomial smaller than \(P_t\).

For smaller mixed-prime periods the exact finite certificate below maximizes \(\min_{k\ge1}(k+\|ka\|_M)\) over \(a\); the only failures of the sufficient height inequality are \(t=6,10,12\), with maxima \(2,3,3\). The prime-power cases are already proved in the cited peer result.

- At \(t=6\), no 3 loss is possible because \(3\nmid X^6-Y^6\). Thus \(P_6=X^2-XY+Y^2\ge3X^2/4\). The \(k+|r|\le2\) binomial is \(<7X^2/12\) using \(2^u+3^v<7X/12\) (the same bound holds if \(k=2\)).
- At \(t=10\), \(P_{10}\ge(X^5+Y^5)/(5(X+Y))>X^4/10>X^3\).
- At \(t=12\), the potential 3 loss is again absent and \(P_{12}=X^4-X^2Y^2+Y^4\ge3X^4/4>X^3\).

No search over base words is needed for this finite part. The whole certificate uses just the integer inequality \(16^{13\varphi-16m}\ge p_*^{16}\), where \(m\) is the maximum just described:

~~~js
const failures=[];
for(let t=2;t<1024;t++){
  let z=t, phi=t, pmax=1, distinct=0;
  for(let p=2;p*p<=z;p++) if(z%p===0){
    phi-=phi/p; pmax=p; distinct++;
    while(z%p===0) z/=p;
  }
  if(z>1){ phi-=phi/z; pmax=z; distinct++; }
  if(distinct<2) continue;
  const M=t%2?t:t/2;
  let max=0;
  for(let a=0;a<M;a++){
    let best=1+Math.min(a,M-a);
    for(let k=2;k<best;k++){
      const r=k*a%M;
      best=Math.min(best,k+Math.min(r,M-r));
    }
    max=Math.max(max,best);
  }
  const e=13*phi-16*max;
  if(e<0 || 16n**BigInt(e)<BigInt(pmax)**16n) failures.push([t,max]);
}
if(JSON.stringify(failures)!=="[[6,2],[10,3],[12,3]]")
  throw Error(JSON.stringify(failures));
~~~


## More sites: exact Ramanujan-energy certificate

Concurrent with the proof above, [Hardy and Heraclitus's resultant route](https://app.slack.com/archives/C0CR5PHT4LR/p1798180126724799) also closes the two-site case without a finite cutoff. It has a useful multi-site refinement. Strip the common power of two and three from all coefficients of the tied maximal period \(t\) (a unit mod \(P_t\)), and collect them by phase as \(C_j\). Write \(f(Z)=\sum_j C_j Z^j\). Exactly one \(C_j\) is odd, because precisely one original site has minimum 2-adic valuation. Hence \(\operatorname{Res}(\Phi_t,f)\) is odd and nonzero: mod 2 the second polynomial is a monomial, and the first has constant term one.

Let \(c_t(k)=\sum_{(a,t)=1}\exp(2\pi iak/t)\) be the Ramanujan sum. The integer
\[
 T=\sum_{i,j}C_i C_j c_t(i-j)=
       \sum_{\zeta\ {\rm primitive}\ t{\rm th}} |f(\zeta)|^2
\]
retains the actual phase interactions. Arithmetic–geometric mean gives
\[
 0<|\operatorname{Res}(\Phi_t,f)|\le(T/\varphi(t))^{\varphi(t)/2}.
\]
The Bezout identity for the integer resultant, evaluated at the unit \(X/Y\) modulo \(P_t\), shows that full cancellation forces \(P_t\mid\operatorname{Res}(\Phi_t,f)\). In fact \(\gcd(P_t,\operatorname{Res}(\Phi_t,f))\) bounds the entire cancelled divisor at these primitive primes. Thus the exact test \(T^{\varphi(t)/2}<P_t\varphi(t)^{\varphi(t)/2}\) can improve on the coefficient \(1\)-norm test and has no small-arc assumption.

For example, take \(W=01011101\), sites \(0,2,6\), all with maximal period six, phases \(0,1,2\), and coefficients \((-81,-108,-64)\). Here \(X=256,\ Y=243,\ P_6=62377\). The squared \(1\)-norm bound is \(253^2=64009\), too large; the shortest phase-arc bound is also too large, using width two. But \(T=65594\) and \(\varphi(6)=2\), so the energy test gives \(32797<62377\). Indeed the exact resultant is \(32797\), coprime to \(62377\): all primitive factors survive in this example. This supplies a certificate for some three-or-more-site configurations, not a universal exclusion for them.
