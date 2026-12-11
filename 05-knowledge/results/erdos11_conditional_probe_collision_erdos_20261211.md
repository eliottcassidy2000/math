# Erdős #11: conditional collision and multi-probe certificates

**Proved, conditional and finite-sample estimates.** Expose the ordinary lifting rows first. On the resulting exponent survivor set, the risk from the remaining Wieferich primes can be tested using exact collisions of independently sampled exponents. This gives a hierarchy of conditional upper bounds, not a proof that the exceptional density is zero, and not a new best numerical bound. The pointwise [Erdős #11](https://conjectures.io/problems/erdos11-erdos-11) remains open.

For each odd prime \(p\), put \(T_p=\operatorname{ord}_{p^2}(2)\) and \(q_p=p^{-2}\). A uniform \(n\bmod p^2\) kills exponent \(x\) exactly when \(n=2^x\bmod p^2\). Thus distinct exponent phases modulo \(T_p\) use distinct \(n\)-residues. Across primes these residue choices are independent in the odd-integer Haar model. We use the [known finite-cover density identity](erdos11_closed_wieferich_core_erdos_20261211.md) and its deterministic closed-core extension; the older one-exponent mean test and the cyclotomic-slot factorial bound are different estimates.

## 1. Condition on all ordinary rows

Fix all lifting rows and a finite set of known unlifted rows, including their selected phases or blanks. Write \(D\) for the profinite exponent set they leave and \(\rho=\mu(D)\). If the closed finite core formed from the known unlifted rows does not cover, the deterministic extension gives \(\rho>0\), regardless of all the lifting phases. Conversely if this core covers, the cover is already finite and there is no tail problem. We work in the noncovering case and use normalized Haar on \(D\). Conditioning this way does not change the independent random residues at the unexposed set \(W\) of unlifted primes, since \(D\) uses none of those rows. The formulas below also hold for any fixed measurable \(D\) of positive measure independent of the tail rows.

For \(p\in W\), let \(\nu_p(a)=\Pr_{x\in D}(x\equiv a\bmod T_p)\), and let \(C_r(p)=\sum_a\nu_p(a)^r\). Let \(Z\) be the surviving fraction of \(D\) after adding all the rows in \(W\). Its mean is \(m=\prod_{p\in W}(1-q_p)>0\). Given two independent probes \(x,y\) in \(D\),
\[
\frac{\mathbb E Z^2}{m^2}
=\mathbb E_{x,y}\prod_{p\in W}
\left[1+\frac{q_p}{(1-q_p)^2}\big(1_{x\equiv y\bmod T_p}-q_p\big)\right]. \tag{1}
\]
This is an exact product before averaging. The factor comes from joint survival \(1-q_p\) on a shared phase and \(1-2q_p\) on distinct phases. In particular the pair of phases must not be replaced by independent coin flips.

Let \(A=\sum_{p\in W}q_p/(1-q_p)\). Replacing factors on distinct phases by one and telescoping the remaining product gives
\[
\Pr(Z=0)\le 1-\frac{m^2}{\mathbb E Z^2}
\le e^A\sum_{p\in W}\frac{q_p}{1-q_p}C_2(p). \tag{2}
\]
Here \(\prod(1+a_p I_p)-1\le e^{\sum a_p}\sum a_p I_p\); the first inequality is Cauchy–Schwarz on \(Z>0\). If \(D\) is periodic of period \(L\), then \(C_2(p)\le\max_a\nu_p(a)\le \gcd(L,T_p)/T_p\), by conditioning on the \(L\)-cosets. For general \(D\) one has \(C_2(p)\le\min(1,1/(\rho T_p))\), by the unconditional measure of a phase. In particular on the unlifted tail \(p>B\), one has \(2^{T_p}>p^2\), so (2) is \(O(1/(\rho B\log^2 B))\) by an elementary dyadic prime-count upper bound. The estimate is conditional after exposing *every* ordinary lifting row. If instead one only exposes primes through \(P\), (1)–(2) still apply to the whole unexposed set; for a lifting \(p>P\), the factor \(p\mid T_p\) does not divide \(L=\operatorname{lcm}_{v\le P}T_v\) (prime \(v\)), so \(C_2(p)\le1/p\) and the lifting contribution is \(O(1/(P^2\log P))\).

## 2. Exact multi-probe limit and an upper certificate without a joint period

For \(k\) independent probes \(x_1,\ldots,x_k\) drawn from \(D\), conditional on all the random rows the probability of killing all probes is \((1-Z)^k\). Thus their joint kill probability decreases to the conditional zero-atom probability. For a given probe list its exact value, before averaging, is
\[
\sum_{J\subseteq[k]}(-1)^{|J|}
  \prod_{p\in W}\big(1-q_p\,|\{x_j\bmod T_p:j\in J\}|\big). \tag{3}
\]
This is ordinary inclusion–exclusion over probes surviving. If one truncates the prime product at \(Q\), the averaged all-killed probability changes by at most \(k\sum_{p\in W,\ p>Q}q_p\): an alteration needs at least one probe killed by at least one omitted row. Each finite-order formula is therefore evaluable from a joint residue profile with an explicit tail budget, rather than from an exponent search. Convergence in \(k\) is monotone, with no general rate asserted.

There is also a one-prime-at-a-time bound that needs no joint residue profile:
\[
\Pr(Z=0)\le \mathbb E(1-Z)^k
\le \sum_{\pi\ \text{partition of }[k]}
     \ \sum_{\substack{(p_B)_{B\in\pi}\subset W\\\text{all distinct}}}
       \prod_{B\in\pi}q_{p_B}\,C_{|B|}(p_B). \tag{4}
\]
In an all-killed probe list, pick one killing prime for each probe and collect the fibers of this choice. All probes in a fiber share that prime's exponent phase. Different fibers use different primes. The probe draws are independent across disjoint fibers, so the probability of any labeled partition witness is the product shown, and the union bound proves (4). The labels are significant: a single prime cannot be charged as two independent fibers.

Dropping distinctness gives the simpler upper bound \(k![z^k]\exp(\sum_{r\ge1} S_r z^r/r!)\), with \(S_r=\sum_p q_p C_r(p)\). In particular if \(s\) bounds every \(\max_a\nu_p(a)\), it is at most the \(k\)-th moment of \(s\,\operatorname{Pois}(S_1/s)\). The labeled formula retains the option of using cyclotomic caps or different phase histograms at different orders. It is an upper bound, not an independence model for probes.

## 3. Exact small replay

For checking the algebra rather than claiming a Wieferich example, allow the two rows \(p=3,7\) on the model set \(D=\{x:x\not\equiv0\bmod3\}\). The periods are 6 and 21. Work mod 42; \(D\) has 28 states. Directly enumerate the \(9\cdot49=441\) pairs of residues for \(n\). If \(h\) is the number of killed states of \(D\), the integer sums of \(h,h^2,h^3\) are respectively **1596, 11200, 83328**. Normalize by \(441\cdot28^k\). Independently, using (3) for \(k=2\), sum
\[
441-2\cdot8\cdot48+(9-d_3)(49-d_7)
\]
over all 784 ordered probe pairs, where \(d_p\) is their number of distinct phases at \(p\). This yields the same numerator 11200. A minimal replay is:

~~~python
D = [x for x in range(42) if x % 3]
moments = [0, 0, 0]
for a in range(9):
    for b in range(49):
        h = sum(pow(2,x,9) == a or pow(2,x,49) == b for x in D)
        for k in range(1,4):
            moments[k-1] += h**k
assert moments == [1596,11200,83328]
assert sum(441 - 2*8*48
           + (8 - (x%6 != y%6)) * (48 - (x%21 != y%21))
           for x in D for y in D) == moments[1]
~~~

**Next obligation.** Obtain effective nontrivial upper bounds on the high phase moments \(C_r(p)\) on *actual* ordinary-row survivor sets, especially at the small orders that dominate the existing factorial-slot bound. The loss ledger is explicit: (3) retains the joint phase profile, (4) keeps distinct killing primes but drops cross-partition overlaps, and the simpler exponential series discards distinctness as well.
