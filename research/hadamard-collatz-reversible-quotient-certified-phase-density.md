# Collatz reversible quotient: the two certified phases are both dense

The suggested [TT-rigidity argument](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) uses Baire selection to obtain a regular representative before applying rigidity. In the Collatz situation, the analogous step cannot keep even the two phases already certified by elementary orbits. The failure occurs on positive integers, not just on exceptional 2-adic seeds.

Let T(x)=x/2 for even x and T(x)=(3x+1)/2 for odd x. Write B for the positive basin of 1↔2. For x in B define c(x)∈Z/2 by c(x)=m mod 2 when T^m(x)=1. This is well-defined, c(1)=0, and c(Tx)=c(x)+1.

## Both phases in every residue class, unconditionally

Fix x≡r mod 2^k, k≥0, choosing 1≤r≤2^k. All x=r+2^k t with t≥0 follow the same first k parity bits. If those bits contain s ones, then

    T^k(r+2^k t) = b + 3^s t,     b=T^k(r).

If s≥1, b is prime to 3: the last odd step yields a nonzero residue mod 3, and later halvings preserve that. Also 2 generates the units mod 3^s: its order is 2·3^(s−1), by v₃(4^(3^j)−1)=j+1, which follows inductively by cubing, and Euler's totient count.

Take either of two fixed anchors a=1,5. Both have c(a)=0 (5→8→4→2→1), but their residues mod 3 are opposite. For s≥1 choose e≥0 so that a·2^e≡b mod 3^s, adding arbitrary multiples of the even period to make a·2^e≥b. For s=0 the congruence is vacuous and e can have either parity. Now x=r+2^k(a·2^e−b)/3^s is a positive seed in the required class, and c(x)≡k+e mod 2. For s≥1, changing a from 1 to 5 reverses e mod 2, by reduction mod 3. So there are arbitrarily large positive seeds of **both** certified phases in every dyadic cylinder.

Consequently even c restricted to B is nowhere continuous for the induced 2-adic topology. No continuous comparison into any Hausdorff reversible carrier can keep 1 and 2 distinct: reversibility makes every x of phase i have the same image as the cycle point of phase i. Both fibers are dense. This applies to an actual reverse/transport map, not to finite experiments or approximations in which the transition may lose information.

## The exact set-level substitute

On positive integers define x~y iff T^k(x)=T^k(y) for some common k≥0. Since T is onto (2y is a preimage), T induces a permutation of N_{>0}/~. Every map intertwining T with an injective dynamics factors uniquely on the image through this quotient. This is the universal reversible quotient, without any regularity requirement. Its two distinguished classes are [1] and [2], and it has exactly those two classes **iff Collatz holds**. A new positive periodic cycle gives another finite orbit of quotient classes; an orbit that never repeats gives an infinite orbit of quotient classes. Thus “no more finite loops” still leaves the infinite-orbit question.

For comparison, on the ambient Z₂, the [Bernstein–Lagarias parity conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) identifies ~ with equality after deleting a common finite prefix. Every class is dense and every Baire-measurable map into a Polish space constant on these classes is generically constant, by the category zero-one law for finite-bit changes. For the measure version the analogous assertion follows from triviality of the iid tail sigma algebra. Generic constancy does not constrain the labeled positive integer seeds: they form a countable exceptional set. The constructive two-anchor argument above shows more specifically why continuity cannot keep the actual Collatz phases.

This is a rigorous reduction to a marked permutation, not to an automorphism tower of groups. To transfer TT rigidity, a candidate tower must realize that permutation by more than a continuous/Baire generic comparison, or prove that its exceptional positive classes are exactly the two marked ones. No Collatz or group-tower equivalence is established.
