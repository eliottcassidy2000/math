# Exactly optimal legal binary fingerprints for two-error four-port recovery

**Sharp for the fixed cyclic interval frame with all old paired reads.** At odd order $n=2m+1\ge3$, binary orientation-digit recovery on actual regular tournaments, against two arbitrary wrong measured bits, needs and suffices to have
$$
r=\lceil\log_2(n-1)\rceil
$$
additional legal fans, measuring each against all old fans. No extra-to-extra comparisons are needed. This makes the [previous logarithmic bounds and exact fingerprint criterion](https://github.com/eliottcassidy2000/math/commit/97e72e95016013773f4757dad168fa446ca7d2cd) exact, by a deterministic construction. It is not a claim for other fixed frames, mixed erasures, or more errors.

## What legality requires in this frame

Start from the cyclic interval frame whose rows are the indicators of all length-$m$ intervals in $\mathbf Z/n$, and let its matrix be $P$. A new fan with frame coordinates $w$ can be supplied by a literal $m$-subset precisely when the class of $P^\mathsf T w$ in $\mathbf F_2^n/\langle\mathbf1\rangle$ has a representative of weight $m$. That means $P^\mathsf T w$ has weight $m$ or $m+1$. The weights here are the number of ones of cyclic length-$m$ window parities of $w$; changing the convention from backward to forward windows only rotates the output.

For $r$ fans put their coordinate words in the columns of one binary matrix; the row at each old port is its fingerprint. The criterion in the linked proof is that all fingerprints must be distinct except possibly one value occurring twice. A repeated triple conceals a triangle, and two repeated pairs conceal a four-cycle, even on actual regular tournaments. Conversely any triangle or four-cycle not so concealed is exposed by an added cross block of even weight at least two; all larger old distances already suffice. This gives the counting lower bound $2^r\ge n-1$. The remaining issue is to achieve this bound with genuine balanced fans simultaneously.

## Make the fingerprints first, then check every window count

Write $\mathbf1_r$ for the all-ones word of length $r$. Take $m$ words $g_0,\ldots,g_{m-1}$, no two equal or complementary, such that in each column the weight differs from $m/2$ by at most one when $m$ is even, and by exactly $1/2$ when $m$ is odd. Such a table always exists at the stated width:

- For $r\ge3$, use the hyperplane on which the first three bits have even parity. It contains exactly one word from every complementary pair. It contains a two-dimensional subspace consisting of the words $(a,b,a+b,a,\ldots,a)$, with each coordinate a nonzero linear form. Every coset of this subspace has two ones per column. Take as many complete cosets as possible and then the remaining one, two, or three words of one coset. With one or three words the column discrepancy is at most $1/2$, and with two it is at most one.
- For $r=1,2$ the only possibilities are $m=1,2$; choose distinct words from different complementary pairs, for instance $0$ or the pair $00,01$.

Set $f_s=g_s+(s\bmod2)\mathbf1_r$, which chooses a possibly different representative from each complementary pair. Use this list of $n$ fingerprints:
$$
 f_0,\ldots,f_{m-1},\quad
 f_0+\mathbf1_r,\ldots,f_{m-1}+\mathbf1_r,\quad h .
$$
The first $2m$ are distinct, so **any** last word $h$ meets the fingerprint criterion. Choose its bits independently to enforce legality.

Fix one column and denote all words by their bits in that column for the rest of the calculation. Define $a_i$ as the parity of the forward length-$m$ window starting at index $i$. From $a_{i+1}+a_i=w_i+w_{i+m}$ we get
$$
a_i=a_0+i\pmod2\quad(0\le i\le m),\qquad
a_{m+s+1}=a_0+m+1+h+g_s\pmod2\quad(0\le s<m).
$$
The first block is alternating. If $m$ is even it contributes $m/2+a_0$ ones; the second block is $g$ or its complement, so $h$ chooses the sign of its discrepancy, at most one. This puts the total in $\{m,m+1\}$. If $m$ is odd the first block contributes $(m+1)/2$ and either choice of the second block gives $m$ or $m+1$ in total. Thus every column gives a legal fan, taking the complement of the physical $P^\mathsf T w$ column when its weight is $m+1$. That complement does not change its class or its read of a zero-row-sum form.

Enumerating the small hyperplane and cosets and then taking sliding parities costs $O(nr)$ bit operations up to the usual word/index bookkeeping, with no random search. An exact check of the construction, including all window weights and the worst duplicate multiplicity, passed all 129 odd orders from 3 through 259. It yields, for example, fingerprints $0,2,6,4,7,5,1,3,0$ in three-bit notation at order nine.

## Archive connections and scope

- [Canonical tiling addresses](https://github.com/eliottcassidy2000/math/blob/2fa9d111424e754f3ba36a81ea206695a49f51a8/05-knowledge/hypotheses/HYP-6825-tournament-metagraph-address-tiling-fibers.md) retain a representative within a physical fiber. Here a complement-pair representative is chosen before enforcing its window legality; the numeric fingerprint is not a tournament isomorphism label.
- [Uniform-incidence constructor audit](https://github.com/eliottcassidy2000/math/blob/2fa9d111424e754f3ba36a81ea206695a49f51a8/session203/uniform-incidence-extraction/audit/CONSTRUCTOR_AUDIT.md) checks a gadget in its exact legal carrier. Here the bound does not follow from having enough abstract codewords; the balanced window calculation constructs their legal representatives.
- [Cross-word pair-twist gate](https://github.com/eliottcassidy2000/math/blob/2fa9d111424e754f3ba36a81ea206695a49f51a8/01-canon/theorems/THM-2380-cross-word-charged-target-correlation-and-pair-twist-gate.md) distinguishes an algebraic selector from the need to supply it by marked transformations. Here the alternating window and last bit are the explicit selector, retaining the old frame.
