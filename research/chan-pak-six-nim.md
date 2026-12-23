# What one extra Nim bit recovers in the two-apex splice

**PROVED, using a finite lemma.** Fix the width. On the family of words supported in any one common interval of at most fourteen sites, the three terminal coefficients and both row weights determine the word if one also gives **bit 1 of the first row’s Nim sum** (the bit worth two). Without this bit, even strong examples coincide. Two legal rows already give injectivity of the triple without side information when the splice is strong. The width restriction governs the common interval, including any internal zeros.

Use only the [corrected run formula](chan-pak-spliced-independent-apices.md). Its $-eXEJ$ term is essential. The census below supersedes calculations with the extra subtraction of the second binary row. A word with letters $2u_i+v_i$ records wins by the two apices $a\to b$ over a forward chain. The chain beats a nonempty terminal $D$ which beats both apices. The terminal response is
$$
 W_D=c_1 H(D)+c_2 K_2(D)+c_3 K_3(D)
     =(c_1+2c_2+3c_3)Q_1(D)+(c_2+3c_3)Q_2(D)+c_3 Q_3(D),
$$
where $Q_j$ counts ordered path partitions with nonempty slots and $K_j$ allows empty slots. The triple measures equality for **all** terminals, equivalently equality for transitive terminals of orders one, two and three by triangularity in $Q$. Words are marked presentations. A collision need not give nonisomorphic tournaments.

Each weight is the count of ones in a row. Each Nim sum is the XOR of their **one-based positions**. Legal means no two consecutive ones in either row. For positive width, strength is equivalent to a nonzero first letter and a nonempty $v$ row. Otherwise the first vertex is a source or $b$ a sink. Conversely both apices can reach the chain and hence $D$, from which they can reach its first chain vertex via an apex and so all vertices.

## The entire degenerate family

**PROVED for every width $n\ge1$.** Write $U,V$ for the ordinary binary values, most significant bit first. Positivity in
$$
 c_3=\sum_{i<j}2^{j-i}3^{n-j}(u_i v_j+v_i u_j)
$$
forces every zero of $c_3$ to have a zero row or to be a single letter 3 at some position $i$ with all other letters zero. Set
$$
 P(w)=\sum_{i<j}w_iw_j(2^{j-i-1}+[j=i+1]).
$$
The three cases give triples
$$
 (1-P(u),U,0),\qquad(1-P(v),2V,0),\qquad(-1,3\cdot2^{n-i},0),
$$
respectively. Indeed with only one active row the only negative contribution in $c_1$ is $-XIF$ for that row first. Fix its first site in gap one and last site in gap zero. If the former precedes the latter, all intervening sites can take either gap. In reverse order only adjacent sites work. The $eEF$ contribution is one. For a lone 3, $YIF$ contributes once in each order. In $c_2$, $IF$ reads the first row of the given order as a binary integer and $eEJ$ adds $V$ once more. Other terms vanish.

Thus the two pure rows coincide across presentations when $U=2V$ for $1\le V<2^{n-1}$, since $P$ is translation invariant. A lone 3 pairs with $U=3\cdot2^{n-i}$ for $i>1$ or $V=3\cdot2^{n-i-1}$ for $i<n$. In both cases the pure row has adjacent ones and $P=2$. There are exactly
$$
 (2^{n-1}-1)+2(n-1)
$$
unordered pairs, counting each pair within a larger fiber. Every pair differs in row weights and every pair fails joint strength or legality. Nim alone loses information even with both full sums, as the pure $V$ on sites $2,3,6,7$ and pure $U$ on $1,2,5,6$ both have zero Nim sums.

## Nine pairs after deleting common exterior zeros

**FINITE-EXACT.** For $c_3>0$, the following are all equal-triple pairs through width fourteen up to common zero padding on the left and right. The last column indicates equal weights in both rows.

| first | second | equal weights |
|---|---|---|
| 13 | 32 | no |
| 1231 | 2312 | no |
| 3201 | 3220 | no |
| 11302 | 30112 | yes |
| 03330 | 20132 | no |
| 01101212 | 20022102 | no |
| 10012220 | 10130102 | no |
| 101321003 | 102110203 | no |
| 102022111 | 102120031 | yes |

Prepending a zero adds a source. Appending a zero is equivalent to prepending a singleton to $D$ by ordered join, multiplying the coefficients by $1,2,3$ respectively. Both operations preserve and reflect triple equality. Each displayed pair of length $l$ therefore gives $15-l$ pairs at width fourteen, totaling 81. Together with the 8,217 degenerate pairs this exhausts the 8,298 unordered pairs in the census below. Shorter widths inject by common padding. Arbitrary longer exteriors can likewise be stripped.

No displayed pair has both words legal. For the two equal-weight pairs the symmetric difference of the first row supports is respectively $\{1,3\}$ and $\{6,8\}$. Two positions at distance two always differ in bit 1, even after an arbitrary common shift. This proves the extra-bit claim. For the first of these pairs the second row difference is $\{2,4\}$, so even both lowest bits together fail. Both words are strong and remain so on appending arbitrarily many zeros. For all nine pairs together the two lowest bits of **each** row suffice without weights, by the four shifts modulo four in the checker.

## A scalar prime can still identify two legal words

**FINITE-EXACT.** Requiring strength, legality, matching weights and matching full Nim sums, the first collision on a prime singleton-terminal count occurs at width eleven. For the words
$$
 10201021003,\qquad 10210020103
$$
the weights are $(3,4)$ and the Nim sums $(15,7)$. Their triples are
$$
 (1313,-28536,36954),\qquad (2133,-31250,38490).
$$
Both give $55,103$, prime by trial division. Exhausting these constrained words through width ten gives just two equal-count pairs, at width seven with $801$ and width ten with $34,637=19\cdot1823$. Prepending any multiple of sixteen zeros preserves equality of the two Nim sums between words since the old positions occupy four bits and the weights agree. This extension loses strength.

The difference for general $D$ is exactly $-1894 Q_2(D)-1536 Q_3(D)$. Every larger terminal strictly separates the pair since $Q_2>0$ by splitting a Hamilton path. Thus the singleton collision cannot be carried to the [sevenfold terminals](chan-pak-two-apex-23-61.md) by retaining the same words.

## Reproduction and the finite lemma

Use the [C++ census](../04-computation/experiments/chan_pak_six_nim.cpp) and [Python checker](../04-computation/experiments/chan_pak_six_nim.py).

    c++ -O3 -std=c++17 04-computation/experiments/chan_pak_six_nim.cpp -o /tmp/splice14
    /tmp/splice14 14
    python3 -B 04-computation/experiments/chan_pak_six_nim.py

The census stores twelve monomial sums in the notation of the splice proof for each apex order. A letter $(x,y)$ in that order updates $X$ to $x$ in gap zero, $(I,Y,E)$ to $(I+xE,y,0)$ in gap one, or $(J,F)$ to $(J+yF,0)$ in gap two. Sum the three substitutions. The twelve monomials are closed under these updates. Each is at most $3^{14}$, so the integer intermediates are within signed 32-bit range. The Python check evaluates the listed pairs independently by the full state transfer.

To save memory the first exhaustive pass records a bit mask at a hash-selected address. Whenever every required bit has already been set, save the fingerprint. Rebuild the mask table only from saved fingerprints and replay all words. Every repeated triple must save its fingerprint on its second appearance and every member then passes the second filter. False positives only add candidates. Sort survivors and compare all three integer coordinates exactly. This yields the finite count without assuming collision freedom of any fingerprint. The 8,217 zero-third-coordinate pairs and the 81 independent positive-third-coordinate witnesses realize this entire count.

**OPEN.** The finite range does not imply arbitrary-width injectivity with the weights or full Nim sums. A constrained collision on an actual prime scalar is weaker than a collision persisting for every terminal. Neither result establishes exact coverage in Chan–Pak.
