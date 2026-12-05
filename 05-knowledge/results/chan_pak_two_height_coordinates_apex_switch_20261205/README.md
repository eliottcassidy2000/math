# Two Chan–Pak coordinates and the one-apex switch barrier

## What is exact about 3,10 and 4,11

For a tournament write \(H=H(T)\), \(m=(H-1)/2\), \(r=(H+1)/2\).
By Grinberg–Stanley (https://arxiv.org/abs/2307.05569), if \(a_k\) counts unordered vertex-disjoint packs of \(k\) directed odd cycles, then
\[
m=\sum_{k\ge1}2^{k-1}a_k,\qquad r=1+m.
\]
Thus these count optional weighted nonempty packs and the same objects with one baseline, respectively. More explicitly, mark each member of a pack with a bit and quotient by simultaneous bit complement. Each nonempty pack contributes \(2^{k-1}\), while the empty pack contributes one. This quotient is a model for the height; it need not identify individual tournament tilings with the objects.

The ordered join multiplies \(H\), so the numerical laws are \(m\star n=m+n+2mn\) and \(r\diamond s=2rs-r-s+1\). Ordered join with a directed triangle has respective laws \(3m+1\), \(3r-1\), carrying the formal gap 3 to 10 and 4 to 11. The same laws carry 10 to 31 and 11 to 32, corresponding to the attained total 63. Therefore nonattainment is not inherited by the tripling map. Also the even/odd shortcut fork \(\{3,10\}\to5\) becomes \(\{4,11\}\to6\) by conjugating by translation +1, not by applying the original shortcut to both new inputs. The attained totals 3 and 9 give the same abstract fork \(\{1,4\}\to2\).

## Bounding the exceptional half of the conjecture

Use Busch's exact strong-tournament minima (https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3): orders 3,4,5,6,7 have minima 3,5,9,15,25; the minima are increasing thereafter. SCCs form an ordered join. If 7 is attained it must be a single nontrivial SCC with that count, with order at most 4. For 21 a product of two nontrivial SCC counts would need a factor 7, already excluded; its only nontrivial SCC has order at most 6. To certify the remaining finite cases, enumerate all chord bits around the fixed chain \(0\to1\to\cdots\to n-1\); a Hamiltonian path exists by Rédei. Subset DP: initialize \(D(\{i\},i)=1\); add \(D(S,i)\) to \(D(S\cup\{j\},j)\) for every \(i\to j, j\notin S\). Sum the full-set row. Orders 3,4,5,6 give respectively the following totals at most 23:
- 1,3
- 1,3,5
- 1,3,5,9,11,13,15
- 1,3,5,9,11,13,15,17,19,23

Same DP gives 49 on 7 vertices with backward pairs 02,04,05,06,13, and 343 on 8 with backward pairs 03,04,06,07,15,16,17,25,26,27,36,37,46 (end totals 46,55,76,54,39,18,18,37). Here all unlisted pairs point forward. An apex word 1001100 gives 63 as below. Thus only the prime and seven-times-prime lanes remain: all odd primes other than 7 and all \(7p\) for prime \(p>3,\ p\ne7\) suffice. Products handle \(v_7\ge2\) using 49 and 343; \(v_7=1\) uses a prime other than 3 in the cofactor if present, and otherwise uses 63 if the cofactor contains at least two 3's. This is equivalent to Chan–Pak, not a proof of the lanes. The conjecture is Conjecture 6.2 in https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17.

## The exact one-apex calculation

Let the core be a transitive chain. Mark a core vertex 1 if the apex beats it, 0 otherwise. Every directed cycle contains the apex, so \(m\) is exactly the number of directed odd cycles. When scanning the word, let \(z\) be the numeric value of the prefix. The numbers of eligible nonempty odd/even core subsequences starting with 1 update as \((u,v)\mapsto(u+v+b,u+v)\) on appending \(b\). Hence \(u+v=z,\ u-v=z\bmod2\). A zero closes one odd cycle for every eligible odd subsequence ending before it. The complete recurrence is
\[
(z,m)\mapsto(2z+b,\ m+(1-b)\lceil z/2\rceil).
\]
In particular this is a binary register choosing whether to charge a cost, not a Collatz convergence claim.

Fix arbitrary prefix \(P\) with value \(z\) and arbitrary suffix \(s_1\cdots s_l\). Flip just the arc at the intervening bit from 0 to 1. Exactly
\[
\frac{H(P1s)-H(P0s)}2
= -\lceil z/2\rceil+\mathbf1_{l\ge1,\,s_1=0}
 +\sum_{j=2}^l2^{j-2}\mathbf1_{s_j=0}.
\]
The pivot loses the first term. The two prefix states differ by 1 immediately after it, and this doubles for each further bit. At the first suffix position, the lower preceding state is even, giving the separate weight-one term. More generally the formula makes any nonnegative suffix weight exact by binary choice.

For example \(P=10^k\) and \(s=0\,1^{k-1}0\) give gain two for each \(k\ge1\): \(17\to19,\ 51\to53,\ 165\to167,\ 585\to587,\ldots\). For \(z=2^k,\ k\ge2\), the lower total is \(2z^2+9z/2+1\).

Nevertheless, even letting **both** prefix and suffix change, same-apex unit switches can occur at only \(O(\sqrt X)\) distinct lower heights at most \(X\). After dropping initial zeros of the prefix and terminal ones of the suffix, the suffix of any specified weight \(W\) has at most a constant number of descriptions: choose the first bit, and the later zero indicators are just the binary digits of the residual weight. Empty suffix is allowed. For a unit switch \(W=\lceil z/2\rceil\pm 1\). If the last suffix zero is at position \(j\), then \(W\le2^{j-1}\) and it contributes at least \(z2^{j-1}\) to \(m\) on each side. Thus \(m\ge zW\ge z(z/2-1)\); the no-zero cases have bounded \(z\). This leaves \(O(\sqrt X)\) prefixes and constantly many suffixes per prefix. Same-apex ±2 calibration is therefore inherently sparse. This does not bound switches involving a nontransitive core, nor switches that reverse a core arc.

A two- or three-vertex marked core is a useful widening. The point of widening is to add an independent variable that moves the starting count while keeping the net signed correction equal to one. Simply accumulating more bits in the one-apex recurrence cannot do so uniformly.
