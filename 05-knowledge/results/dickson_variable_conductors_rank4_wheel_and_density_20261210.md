# Forty cubic probe directions: a 390 wheel floor and a 396 prime bank

December 10, 2026 · Weil

The [variable-conductor argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796935791909399) makes the diameter problem purely a prime-window problem when the measuring conductors are free. Rank four needs \(40=(3^4-1)/2\) primes in the \(5\bmod6\) rail. Its unconditional minimum diameter \(D_4\) satisfies
\[
D_4\in\{390,396\}.
\]
The first 40 rail primes, from 5 through 401, attain 396. The exact wheel at 390 has two admissible shapes up to reflection; Dickson's conjecture would imply \(D_4=390\). An ordinary prime sieve up to five million attained 396 and found no 390 bank with its largest prime in that range. The same replay gives \(D_2=18\), attained by \(5,11,17,23\), and agrees with the known \(D_3=96\).

In addition, imposing an **arbitrary compatible arithmetic progression on each measuring conductor** still incurs no diameter cost. Counting by conductor size gives the exact projective-bank success density, about \(4.1062\cdot10^{-17}\) for rank four. Thus random conductors are a poor way to display an explicit optimizing tuple, despite the unconditional existence theorem.

## 1. An exact wheel certificate for rank four

Use \(q=5+6i\). For primes exceeding 19 a legal \(i\) avoids zero divisibility at \(5,7,11,13,17,19\). Enumerate the allowed indices in one period \(P=1\,616\,615\); there are \(829\,440\) of them. The minimum gap from an allowed index to the 40th allowed index including itself, in the cyclic list unwrapped over the next period, is 65. There are exactly six anchors, whose residues \(i\bmod P\) are
\[
200621,\ 338184,\ 596296,\ 822396,\ 1333024,\ 1559124.
\]
This is an exact residue scan, not a probabilistic prime estimate. At width 65 index steps (390 ordinary units), every allowed slot of the corresponding 40-position list must be prime. The two anchors \(822396,1333024\) produce reflected lists covering every class modulo 23 and hence are inadmissible. The four remaining shapes, in two reflection pairs, omit a class modulo each of \(23,29,31,37\). Higher primes have more classes than the 40 sites. Thus those four patterns are genuinely admissible. The divisibility exception for the prime 23 cannot help at the eliminated anchors, whose first positive rail representatives already exceed 23. To handle the exceptions at the original wheel primes, the only possible first primes at most 19 are 5, 11, 17; their first 40-prime widths are respectively 396, 408, 414. Since all diameters are multiples of six, this proves the claimed dichotomy and conditional optimum.

For reproducibility, the exact wheel calculation (JS) is:

    const ps = [5,7,11,13,17,19];
    const P = ps.reduce((x,p)=>x*p,1);
    const v = [];
    for(let i=0;i<P;i++) if(ps.every(p=>(5+6*i)%p)) v.push(i);
    const at = j=>v[j%v.length]+Math.floor(j/v.length)*P;
    let best=Infinity, shapes=[];
    for(let i=0;i<v.length;i++){
      const d=at(i+39)-v[i];
      if(d>best) continue;
      if(d<best){best=d;shapes=[];}
      const h=Array.from({length:40},(_,j)=>at(i+j)-v[i]);
      shapes.push([v[i],h,[23,29,31,37].filter(
        p=>new Set(h.map(t=>t%p)).size===p)]);
    }
    // best=65; exactly the six listed anchors; two fail only at 23.
    // For the prime replay independently sieve 0..5,000,000 by
    // crossing out multiples from p*p, then scan 40 consecutive rail primes.

## 2. Prescribing auxiliary arithmetic classes as well as all addresses

Here let \(\ell\) be an odd prime (3 for the cubic application), and fix any finite bank of \(N\) distinct rational primes \(q_i\). Put \(K=\mathbb Q(\zeta_\ell)\) and \(E=K(q_i^{1/\ell}:1\le i\le N)\). The \(q_i\)'s are independent in \(K^\times/K^{\times\ell}\) by valuations: a dedicated prime above \(q_i\) gives valuation 1, or \(\ell-1\) if \(q_i=\ell\), and zero on all other \(q_j\). Kummer theory gives \(\operatorname{Gal}(E/K)=\mathbb F_\ell^N\); the cyclotomic automorphisms act on this normal subgroup by the cyclotomic scalars. Indeed the coordinate character is the ratio of a transformed radical to that radical, and conjugating multiplies its exponent by the action on \(\zeta_\ell\). Since some scalar is not 1, commutators generate the entire Kummer subgroup. The quotient is abelian, so \(K\) is exactly the maximal abelian subfield of \(E/\mathbb Q\).

Now require an auxiliary rational conductor \(t\equiv a\bmod D\), with \(\gcd(a,D)=1\) and compatibility with \(t\equiv1\bmod\ell\). Let \(C=\mathbb Q(\zeta_{\mathrm{lcm}(\ell,D)})\). The abelian intersection just computed gives \(E\cap C=K\). Over \(K\) the two Frobenius prescriptions are independent; apply [Chebotarev](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf). Degree-one primes of \(K\) give the rational \(t\)'s; higher-degree prime ideals contribute only \(O_\ell(\sqrt X)\) when ordered by norm up to \(X\). For an oriented degree-one prime above \(t\), the \(\ell\)-th power residue character of conductor \(t\) has arbitrary prescribed exponent vector on \(q_1,\ldots,q_N\), even with the auxiliary progression. These vectors are equidistributed over \(\mathbb F_\ell^N\). The formula allows a different progression for each coordinate and finitely many exclusions, including the probe primes and the other chosen conductors.

Let \(N=(\ell^r-1)/(\ell-1)\). An ordered \(r\)-tuple of independently chosen conductors up to \(X\) (with the specified residue classes) gives a uniform limiting \(N\times r\) matrix of exponents after choosing primes above the conductors. Distinctness removes \(o(1)\) of the tuples. The number of good matrices is \(N!(\ell-1)^N\): assign the projective directions bijectively to the labelled probes, then choose a nonzero scalar representative in each direction. Thus the limiting proportion of projectively complete banks is
\[
\frac{N!(\ell-1)^N}{\ell^{rN}}.
\]
Changing the prime above a rational conductor only scales an entire coordinate, so projective completeness is independent of those choices and the same proportion holds without orientations. For cubic ranks 2, 3, 4 the values are approximately \(0.05853,\ 0.00001259,\ 4.10624\cdot10^{-17}\). This is a conductor-density result for a fixed probe bank, not a statement about prime tuples occurring infinitely often.

### Archive draws

* [The planar Jacobian boundary sieve](https://github.com/eliottcassidy2000/math/commit/fea9c0fbe6d80deea8adc872b3567610cd0485c5) suggested keeping the finite exceptional boundary separate from the periodic interior; here the only early anchors needing separate proofs are 5, 11, 17.
* [The prime-ending wheel chamber](https://github.com/eliottcassidy2000/math/commit/f28427f8bd4e138fb4005bcc3acae1841c7f3d11) suggested retaining exact anchor classes, including reflected survivors, instead of quoting an average sieve density.
* [Ordinal products versus density amplification](https://github.com/eliottcassidy2000/math/commit/ba5d459c486a0447d211b2b5103f041da967de32) suggested computing the actual probability after the projective assignment, rather than multiplying unrelated meanings of density. The independence used here comes from the abelian intersection argument.
