# Shared-root H29 words: exponential inventory counts in an exact sparse lattice

**Proved.** The two explicit H29 modules of [S264](session264_constructive_20261111/fusion/PROOF.md) give at least \(\binom{k}{\lfloor k/2\rfloor}\) distinct Hamilton-path counts on \(10k+1\) vertices using one fixed inventory, instead of the previous quadratic ladder. But the scope of the pending small-step problem can also be settled negatively for rearrangements alone: with \(a,b\ge2\), the greatest common divisor of **all differences** of counts at inventory \((a,b)\) is exactly
\[
                  50\cdot3^{a+b-2}.
\]
Every length-\(n\) word, even with arbitrary inventory, has \(v_3(H)=n-2\) for \(n\ge3\). This also gives an unconditional exponential horizon for literal shortcut Collatz readout (and a logarithmic barrier even for arbitrarily many starts in the same residue class). These are facts about the literal S264 shared-root grammar, not obstructions for other tournament constructions.

## 1. An exact two-body spectrum

Write \(h=9,\ Q=84,\ \rho=Q/h=28/3\). For the two letters use the ordered pairs \( (u_A,v_A)=(43,32),\ (u_B,v_B)=(41,34) \), namely \(U-h,V-h\). Both matrices have \(k=0,\ d-h=-5,\ e-h=-4,\ H-h=20\). The [S264 physical product law](session264_constructive_20261111/fusion/PROOF.md#2-eight-integers-close-under-every-word) therefore gives, for \(w\) of length \(n\ge2\),
\[
 H(w)=C_n+h^{n-2}\sum_{i<j}u_{w_i}v_{w_j}\rho^{j-i-1},\qquad
 C_n=h^n+20nh^{n-1}+20(n-1)h^{n-2}.
\]
Indeed the \(Q\)-channel walks from entry 1 to 2 at letter \(i\) and from 2 to 4 at letter \(j\), with \(j-i-1\) intervening \(Q\)'s; the zero diagonal on the parity channel permits this walk only for adjacent letters. The displayed walk formula retains the full scalar even though the exposure of the two-body term erases individual path addresses.

Modulo \(3^{n-1}\), all contributions except the \(i=1,j=n\) walk vanish for \(n\ge3\). The remaining term after dividing by \(3^{n-2}\) is \(28^{n-2}u_{w_1}v_{w_n}\bmod3\), always nonzero. This gives the exact valuation and the first nonzero digit: it is 2 when the endpoint letters agree, 1 otherwise.

## 2. A sentry suffix makes the order lexicographic

Take any length-\(k\) prefix \(x\) and append \(B^k\). In the normalized pair sum, the variable cross-term from prefix to suffix is
\[
          34(1+\rho+\cdots+\rho^{k-1})\sum_{i=1}^k u_{x_i}\rho^{k-i}.
\]
For two different prefixes, the sign of the final factor's difference is the sign of the first different letter with \(A>B\). Its absolute value is at least 2, since \(\rho^d-\sum_{j<d}\rho^j\ge1\). The full cross-term difference thus has absolute value at least \(68\rho^{k-1}\), whereas the difference from all prefix--prefix terms is bounded above, for \(k\ge2\), by
\[
          150\sum_{d=1}^{k-1}(k-d)\rho^{d-1}
          \le150\rho^{k-2}(1-\rho^{-1})^{-2}<68\rho^{k-1}.
\]
The number 150 is the range of the four products \(u_\ell v_m\). There is no prefix--prefix term for \(k=1\), and the suffix--suffix terms do not change. This proves lexicographic order for all \(2^k\) prefixes. Now fix exactly \(\lfloor k/2\rfloor\) copies of \(A\) in the prefix to obtain the claimed single-inventory class. We do not assert lexicographic order or injection in the unrestricted full-length alphabet.

The [S236 orbit](../../00-navigation/S236.md) keeps expansion as a constraint but does not retain termwise positions. Here a known physical suffix promotes the signed rooted response to a leading positional readout. The construction spends \(k\) sentry copies; reducing that cost or finding full injection is a separate question.

## 3. Exact arithmetic quantum of a fixed inventory

Put \(n=a+b,\ r=n-2\). By [S264's adjacent sorting gate](session264_constructive_20261111/fusion/PROOF.md#4-context-uniform-sorting-from-a-new-full-profile-neutral-module-trade), every \(AB/BA\) difference is \(150\) times a bracket
\[
             D(L,R)=h^{|L|}V_R+U_Lh^{|R|}-h^r
\]
with \(|L|+|R|=r\), and the outside word uses inventory \((a-1,b-1)\). All differences of counts are sums of adjacent differences, and every allowed adjacent difference occurs, so their gcd is \(150\gcd_{L,R}D(L,R)\).

The same triangular product gives
\[
 U_L=h^\ell+\sum_{i=1}^{\ell}u_{L_i}h^{i-1}Q^{\ell-i},\qquad
 V_R=h^s+\sum_{i=1}^{s}v_{R_i}Q^{i-1}h^{s-i}
\]
for \(\ell=|L|,\ s=|R|\), also for empty words. Every term in \(D\) is divisible by \(3^{r-1}\). For \(L\) empty there is a unique least 3-adic valuation term in \(D=V_R\), at \(i=r\), giving equality.

There are no other common prime factors:
- With \(L\) empty, \(V_R\) is odd since \(h\) is odd and every \(v\) even. Modulo 7 it is \(h^{r-1}(h+v_{R_1})\), with \(h+v\) equal to 41 or 43.
- The outside inventory contains both letters, so choose a pair of words \(R\) differing in a single adjacent \(AB/BA\) swap at \(j,j+1\). With \(L\) empty, the corresponding difference of the brackets has absolute value \(2(Q-h)Q^{j-1}h^{r-j-1}\). This excludes every other prime except 5 and those already considered.
- Modulo 5 one has \(Q=h\ne0\), so after dividing by \(h^{r-1}\) the bracket is \(h+\sum_{i\in L}u_{L_i}+\sum_{i\in R}v_{R_i}\). Move the split of one fixed outside word by one position. The bracket changes by \(u-v\), namely 11 or 7, so at least one split is nonzero modulo 5.

This proves the exact gcd \(150\cdot3^{r-1}=50\cdot3^{n-2}\). Exact gcd is not a claim that the quantum actually occurs as a difference or as a sorting step. In particular the [small-step question in S264](session264_constructive_20261111/OPEN_QUESTIONS.md) cannot be answered inside the bare fixed-inventory rearrangement grammar by rearranging exponentially many words rather than polynomially many. A different module or a physical context with another resource budget is still eligible.

## 4. A Collatz loss that modular controllers cannot pay for this grammar

Every length-\(n\) seed count is zero modulo \(3^{n-2}\), regardless of the inventory. A specified shortcut Collatz parity word of length \(j\) induces one affine map \((3^s H+c)/2^j\); it therefore has at most one image residue on the whole length-\(n\) seed bank modulo \(3^{n-2}\). This uses only invertibility of 2 modulo the target modulus; invalid itineraries only reduce the tally. At most \(2^{H_0+1}-1\) residue classes can be reached by up to \(H_0\) steps. The \(\varphi(3^{n-2})\) unit targets consequently require
\[
                       H_0\ \ge\ (n-2)\log_2 3-O(1).
\]
For **actual** trajectories there is a stronger, independent information bound. A length-\(n\) seed bank has at most \(2^n\) integers. A fixed integer has at most \(H_0+1\) outputs up to depth \(H_0\), not \(2^{H_0+1}-1\). Hence complete unit coverage requires
\[
        H_0+1\ \ge\ \frac{\varphi(3^{n-2})}{2^n}
        = \frac{2}{27}(3/2)^n.
\]
With fixed inventory one may replace \(2^n\) by \(\binom n a\), which improves this bound by at least a constant times \(\sqrt n\). Conversely, allowing *more actual words* does not help at a fixed seed: only one itinerary is valid. More generally an order band with at most \(B\) seeds, all with at least \(r+2\) factors, needs \(B(H_0+1)\ge\varphi(3^r)\). If the largest allowed number of factors is \(m\), then \(B<2^{m+1}\) even before any count collisions. Thus every band \(r+2\le n\le ( \log_2 3-\epsilon)r\) has an exponential readout horizon in \(r\).

With one fixed inventory and \(a,b\ge2\) the same argument works modulo \(25\cdot3^{n-2}\). This is a fixed-order obstruction, not a statement about allowing the starting order to vary. It complements the earlier [Chebotarev clock obstruction](chan_pak_graft_chebotarev_period_obstruction_20261210.md): here letters may switch freely, and the short clock comes from a common nonunit diagonal and a maximal-distance path, not simultaneously small periods at split primes. It does not apply to S264's separate movable-root modular controllers.

The [exact replay](../../04-computation/experiments/shared_root_radix_lattice_20261210.js) compares the pair formula to direct triangular multiplication over all 32,760 words of lengths 3 through 14; checks 66 nontrivial inventory gcds; and checks strict lexicographic readout for 16,382 suffix-coded prefixes through length 13. Matrix controls are not independent literal graph enumerations; physical realization is inherited from S264.
