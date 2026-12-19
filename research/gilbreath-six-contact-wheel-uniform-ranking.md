# The three Gilbreath six-contact CRT wheels have a stable exact ranking

The [three-template wheel calculation](https://github.com/eliottcassidy2000/math/blob/fa4ed60fe996374e16e6052840a0f5481798296b/research/gilbreath-six-contact-template-minimal-interloper-wheels.md) found that the third word certifies the largest fraction through 31 and 97. In fact it wins at every cutoff $Y\ge19$. The first and second trade places exactly once: through 19 the first beats the second, but at 23 and every later cutoff the second beats the first. Below 19 the three coverages are zero. These comparisons are for a uniform residue conditioned on local admissibility of the fourteen marked offsets, not for actual prime occurrences.

Let $A,B,C$ denote the words in the linked note's order, and let $M_i(Y)$ be the sum, over all $i$-subsets of the residual interlopers in that template, of the probability that none of that subset has been killed by the wheel. Missing probability is $M_1-M_2+M_3$; for $C$, $M_3=0$. The exact three vectors at 23 are
$$
A:(1600,800,105)/945,\qquad
B:(1860,880,105)/1134,\qquad
C:(1404,400,0)/1134.
$$
They follow by multiplying the number of permissible residues that avoid each subset at 13, 17, 19 and 23, and summing by subset size as in the original inclusion-exclusion. Through 19 the certified fractions are respectively $2/105,2/126,8/126$. There are no full covers below 19: $A,B$ have three holes and at most two distinct test primes; in $C$ offset 8 cannot be killed by 13 or 17.

At every prime $p\ge29$, the number $d_p$ of admissible start residues is the same across the three templates, and all residual offsets have distinct classes avoiding the marks. At 29 and 31, the only possible collisions are at differences 58 and 62, respectively: in each template there is exactly one such pair, both members marked (check the doubled partial sums), so $d_{29}=16$ and $d_{31}=18$. At primes $p\ge37$ the even offsets are distinct because the span is at most 68; thus $d_p=p-14$. For each new prime, all three coordinates evolve by the same diagonal map
$$
M_i\longmapsto (1-i/d)M_i,\qquad d=d_p.
$$
For a comparison of two templates write $\Delta_i$ for their differences and $U=\Delta_1-\Delta_2+\Delta_3$ for the difference in missing probability. Then
$$
U'=(1-1/d)U+(\Delta_2-2\Delta_3)/d.
$$
At 23, compare each of $A,B$ to $C$, and $A$ to $B$. In all three comparisons $\Delta_3\ge0$, $\Delta_2>2\Delta_3$, and $U>0$, directly from the displayed fractions. All three strict rankings persist: under the diagonal map, the multiplier on $\Delta_2$ is larger than that on $\Delta_3$, and the identity above preserves $U>0$. In particular direct enumeration of more wheel cutoffs is not needed.

The same diagonal map isolates the leading ratio of missing fractions:
$$
\lim_{Y\to\infty} U_A(Y):U_B(Y):U_C(Y)=480:465:351,
$$
where $U_T$ now denotes the missing fraction for template $T$. Indeed terms with $i>1$ divided by the singleton multiplier product tend to zero since $\sum_p1/p$ diverges. The ratios are the singleton coordinates at 23 scaled to a common denominator. Note that the best coverage at *each* sufficiently large cutoff need not coincide with the smallest one-class CRT modulus.
