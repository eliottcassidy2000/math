# Exact lifetime of a hidden 2 in a Gilbreath binary sea

In the normalized absolute-difference rule, suppose a binary row has a zero at site \(j\), and replace that zero by a 2. Let its nearest 1 on the left and right be at distances \(L,R\ge1\). There are no other high marks in that zero run. The last time at which the inserted 2 has a descendant equal to 2 is exactly
\[
 T=\begin{cases}
 a+b,&a\mathbin{\&}b=0,\\
 (a\mathbin{|}b)\mathbin{|}(2^h-1),
    &h=\max\{i:\text{bit }i\text{ of }a\mathbin{\&}b\text{ is }1\},
 \end{cases}\qquad a=L-1,\quad b=R-1.
\]
Row zero counts as time zero. For example, with both nearest ones four sites away, the naive zero-run width permits survival through row six, but cancellation forces the last 2 to occur in row three. This is an integer model **after** restriction to \(\{0,1,2\}\); it is not a claim that deleting a composite from the original primes commutes with evolution. It refines the [maximum-cone Pascal kernel](https://github.com/eliottcassidy2000/math/blob/e9b685aeef9a10e75d3c5a7b9e8c25c6547cc55f/05-knowledge/results/cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md) and the [masked high-bit transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797061268429619).

## Which spacetime cells are hit

A descendant at spatial index \(i\), depth \(t\), is 2 exactly when its seed interval \([i,i+t]\) contains the marked site and contains no 1, and \(\binom{t}{j-i}\) is odd. The necessity of no 1 is maximum rigidity. When the window contains no 1 the entire cone lies in \(\{0,2\}\), where division by two gives binary XOR and hence the Pascal coefficient. Write \(k=j-i\), \(s=i+t-j\). The criterion says \(0\le k\le a\), \(0\le s\le b\), and \(k\mathbin{\&}s=0\), by Lucas. The time is \(k+s\). This also determines the number of descendants at any time: count the submasks \(k\) of \(t\) in \([\max(0,t-b),\min(a,t)]\).

To maximize a carry-free sum, scan bits from the top. Above the highest common set bit of \(a,b\), keep exactly the two bound prefixes: a first decrease at any such bit loses that union bit, and the other operand cannot gain it while its own higher prefix is fixed. At the first common set bit \(h\), one operand can keep its 1 and the other must drop to 0. The dropped operand is now unconstrained on all smaller bits and can fill them with ones while the other takes zeros. This attains the largest possible prefix and every lower bit. If no common set bit exists, taking both bounds already attains \(a+b\).

## Multiple marks and an exact random-placement lifetime

In a zero run of length \(n\) bounded by 1s, put marks at arbitrary positions by changing zeros to 2. Separate zero runs cannot contribute to the same maximum-2 cone, because the intervening 1 blocks it. Within a run, at depth \(t<n\) the entire new high-bit row of length \(n-t\) is the ordinary rectangular Pascal difference map on the mark vector, of rank \(n-t\) by its distinct leftmost pivots. At depth \(n\) the marks are gone.

In particular, if the mark bits of this *one finite model run* are independent fair bits, its extinction time \(\tau\) (the first row with no 2 descending from that run) satisfies
\[
 \Pr(\tau\le t)=2^{-(n-t)}\quad(0\le t\le n),\qquad
 \mathbf E\tau=n-1+2^{-n}.
\]
The probability follows from the kernel dimension of the rectangular binary map; binary regions are absorbing, so there is no need to test every earlier row. No claim of random independent marks on prime data is used.

The integer criterion retains exactly where the initial ones occur plus the Pascal taps. A fixed-modulus probe cannot distinguish the inserted 2 from zero modulo 2; even in this small model, that missing integer bit controls a sharply computable amount of future activity.

## Checks

The carry-free maximizing formula was checked against all \(4,096\) distance pairs \(1\le L,R\le64\). Literal absolute differences on the interval bounded by the two ones verified all \(76,761\) spacetime cells for \(1\le L,R\le18\). The proof covers all finite distances and all placements of marks in bounded zero runs.
