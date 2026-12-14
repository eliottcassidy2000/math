# Erdős 25: density for bounded support rank with finite shared exponent menus

**Theorem.** Fix a finite core of primes and bound its part of every modulus by divisibility into one fixed \(B\). Let \(d,K\) be fixed. Choose arbitrary distinct moduli, one arbitrary residue for each, and arbitrary finite activation times \(T_m\ge m\). Suppose each modulus uses at most \(d\) distinct outside primes. Call an outside prime shared if it occurs in two **different outside-support sets**. For each shared prime, allow at most \(K\) distinct positive exponents across the rows: the exponents themselves can be arbitrarily large and the menu can vary from prime to prime. For a prime private to just one outside support, the exponents are unrestricted. Then the survivor set has natural density equal to its unactivated profinite Haar mass.

In particular this answers the density question for **arbitrary fixed-rank squarefree moduli**, without any support-overlap restriction. It is not a proof of unrestricted [Erdős #25](https://www.erdosproblems.com/25). The [arbitrary-power rank-two theorem](https://github.com/eliottcassidy2000/math/blob/f3ffa5c530afa7cb74fe1e33b3e7e57e90756a42/research/erdos25_two_outside_primes_no_overlap_restrictions_20261214.md) needs no menu bound and is stronger in that respect at rank two.

## Project onto the exact overlap, not just onto its primes individually

Work in a fixed core stratum \(n\equiv c\bmod B\), with residue coordinates \((n-c)/B\). A compatible pure-core row covers the whole stratum eventually, so assume none. A remaining compatible row \(e\) has outside support \(S_e\), Haar mass \(w_e\), and a product of named balls \(A_e\). Each outside modulus occurs at most \(\tau(B)\) times since the original moduli are distinct.

For a finite row set choose \(0\le x_e\le w_e\). For every nonempty set \(I\) of shared primes and each exact box \(U\) on those coordinates that is an actual projected row box, impose the capacity
\[
   \sum_{e:\ I\subseteq S_e,\ A_e|_I=U}x_e\le \mu_I(U).
\]
Only projections of size at most \(d\) occur. The target is \(W=\sum x_e\). Let \(Z=\sum_e(x_e/w_e)1_{A_e}\). We claim a uniform bound \(\operatorname{Var} Z\ll_{B,d,K}W\).

For different supports with nonempty intersection \(I\), their overlap is entirely on shared primes and
\[
 \mathbb E\big[(x_e/w_e)1_{A_e}(x_f/w_f)1_{A_f}\big]
 =\frac{x_e x_f\,\mu_I(A_e|_I\cap A_f|_I)}
        {\mu_I(A_e|_I)\mu_I(A_f|_I)}.
\]
Hold \(e,I\) fixed and sum in \(f\), enlarging to all rows containing \(I\) in the nonnegative sum. The resulting aggregate function on \(I\) is
\[
 U_I(v)=\sum_{f:\ I\subseteq S_f}
       \frac{x_f}{\mu_I(A_f|_I)}1_{A_f|_I}(v).
\]
For any given exponent vector on \(I\), a point \(v\) lies in just one box of that shape. Its total contribution is at most 1 by the exact box capacity. Hence \(U_I\le K^{|I|}\), even when rectangles of different shapes cross. The entire sum for fixed \(e,I\) is at most \(K^{|I|}x_e\). Sum over nonempty \(I\subseteq S_e\). Disjoint supports have zero covariance.

For identical supports, use the exponent convolution from the rank-two proof, with \(d\) in place of 2: ignoring incompatible pairs, the unweighted joint mass is at most
\[
 \sqrt{w_e w_f}\prod_{p\in S_e}p^{-|a_{e,p}-a_{f,p}|/2}.
\]
After multiplying by \(x_e/w_e,x_f/w_f\) and summing per exponent vector, the \(\ell^2\) vector norm squared is at most \(\tau(B)\sum x_e\) on that support by \(x_e\le w_e\). The convolution kernel has \(\ell^1\) mass at most \(\big((1+2^{-1/2})/(1-2^{-1/2})\big)^d\). This part handles private primes with arbitrarily deep exponents, and includes diagonal terms. Thus the variance claim follows.

## Infinite packing or a summable cover of genuine rows

If the supremum of packed mass over finite prefixes is infinite, Chebyshev supplies finite row prefixes of arbitrarily small Haar survival. Each finite prefix also has its exact Haar density arithmetically after its delays. This squeezes the full delayed survivor to natural density zero.

If the supremum is finite, finite linear-program duality gives nonnegative charges on exact projection boxes and on individual rows, whose total cost (charge times Haar mass) is bounded by that supremum. For each row the sum of its box charges plus its own charge is at least 1. Clip charges at 1 and take a diagonal limit over the increasing finite prefixes: each row has at most \(2^d-1\) relevant projections, so its constraint survives. Select coordinates of the dual whose charge is at least \(2^{-d}\). Every row is selected individually or projects to a selected box, and the sum of the masses of these selected objects is finite.

We prove the bounded-packing case by induction on \(d\), with \(d=0\) periodic. Retain finitely many selected boxes and all the **original rows** that project to them, not the boxes as new prohibitions. Move their finitely many primes into the core. Those primes were all shared, so each had a finite set of exponents in the entire current system. Enlarged core precision is therefore bounded. Every retained outside support has lost at least one prime. Any prime shared among the new distinct supports was shared among old distinct supports, so the same \(K\) condition passes to the smaller rank. The induction hypothesis gives equality of arithmetic and Haar density for this retained subsystem, in the fixed stratum. To justify the stratum when enlarging the core, include \(B\) in its new finite partition of residue classes and sum only the classes inside the given one.

Finitely many individually selected rows may be added without enlarging the core: the retained box subsystem is approximable in arithmetic upper density by its finite original prefixes, since its natural hit density equals Haar and the finite-prefix Haar masses converge to it. Adding a separate finite periodic family preserves this approximation and equality. Finally, omitting the tails of the selected objects has arbitrarily small arithmetic and Haar cost. Indeed if an original delayed row below cutoff \(X\) hits a projected box of modulus \(D\), then \(D\le m\le T_m\le X\). The arithmetic count of the box within the stratum is at most \(X/(BD)+1\le 2X/D\). If \(D>X\) it cannot be hit by an active row there. The same argument applies to individually selected rows. This makes the cover a uniform tail majorant without activating any extra forbidden classes. Induction and averaging the finite \(B\) strata finish the proof.

**Dictionary.** In the rank-two argument a compatible overlap is a chain. Here crossing boxes are legal; charge their exact shared-coordinate projections and sum by the number of available exponent shapes. The proof retains two logically different controls: same-support convolution and different-support projection capacity. The decisive restriction is not bounded exponents everywhere, but finite menus on primes that can witness *cross-support* covariance. Removing that menu restriction for arbitrary rank is the next test.
