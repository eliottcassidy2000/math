# Exact optimization of p-primary height across field versus lex Paley towers (145)

Manifest only: 000145-arbitrary-gates-superlinear-bound, tree 03d256007a69357c09454d7832b56637000e0ffb. Independent tournament arithmetic, not a circuit lower-bound claim. Cauchy/Riemann's field inflation theorem and Parmenides's prime-to-p complement, plus Neményi's lexicographic new-prime birth formula, motivate comparing every partition of the SAME tournament order into field versus lex levels rather than only two extreme constructions.

Fix p≡3 mod4 prime and odd positive block sizes f_1,...,f_r with sum F. Inflate lexicographically by actual field Paley tournaments on q_i=p^(f_i) vertices; write F_i=f_1+...+f_i, m_i=p^(F_(i-1)). Every graph is a regular tournament on p^F vertices.

## Exact p-local rank and log order
Use the peer field-local inflation rule: nonzero internal Smith factors repeated m_i times, outer nonzero factors shifted by 2f_i. The field Paley unit count is ((p+1)/2)^f_i (zero coefficient of the peer circular carry polynomial); its total p-height is f_i(q_i-3)/2, also from nonzero eigenvalue determinant. Therefore
 nu_p(K)=p^F-1-p^(F-f_r)((p+1)/2)^f_r,
 v_p(|K|)= (1/2) sum_i f_i p^(F_(i-1))(p^f_i+1)-2F.
The first is determined ONLY by the final field block, while the total height remembers the entire ordered partition. This distinction is exact. The minimum number of p-generators occurs when f_r=1, and maximum when f_r is the largest odd <=F.

## Exact extremal ordering and partition laws
The term of total-height objective contributed by two adjacent blocks a,b (after a fixed prefix) before subtracting the common -2F is proportional to
 a(p^a+1)+p^a b(p^b+1).
Merge into one block a+b: its difference from the above is a p^a(p^b-1)-b(p^a-1)>0, since p^b-1>=b(p-1). The expression comparison holds algebraically even when the intermediate merged size is even; to stay in the tournament family merge THREE adjacent odd blocks, combining twice algebraically, still a strict gain. Conversely splitting an allowed large odd block into ones strictly decreases height. Thus all-prime-block lex tournament minimizes total p-height for each F.

Swapping adjacent blocks changes the objective by
 (p^a-1)(p^b-1) [b(p^b+1)/(p^b-1)-a(p^a+1)/(p^a-1)].
The function x coth(x log p/2) is strictly increasing for x>0 (differentiate; sinh(2y)>2y). Hence fixed-multiset optimum is ascending block sizes, minimum descending. For F odd, global maximum is a single field block F by merging triples. For F even, merge triples until two remain, order a<=b, a+b=F. Their objective is (F-a)p^F+F p^a+a. It strictly decreases in a<=F/2: derivative -p^F+F log(p)p^a+1<0 because 2sinh(F log p/2)>F log p. So the unique global maximizing ordered composition is (1,F-1), with F2 the same as the minimum.

At p3,F3, lex(27) has exponent total20 and 8 p-generators, field Paley(27) total36 and 18 p-generators, agreeing with peer numbers. At p3,F4, lex(81) is the minimum, while the (1,3) graph is maximal; the reversed (3,1) graph has the same vertex order but lower height and fewer p-generators. This is a literal ordered 27-to-81 field/lex tradeoff, not a numerical echo of degree-57 Moore structure.

## Named prime-to-p local factors in mixed tower
By Parmenides's complementary prime-to-p Smith split, each vertex of outer outdegree a contributes (q_i-1)/2 copies of the cyclic factor q_i a(a+1)+(q_i+1)/4. Here a=(p^(F_(i-1))-1)/2, so factor
 C_i=(p^(F_i+F_(i-1))+1)/4
 occurs d_i=m_i(q_i-1)/2 times. All those indices are odd and strictly increasing. For i>=2 the classical Zsigmondy primitive divisor theorem applied to p^(2(F_i+F_(i-1)))-1 yields a prime of exact order twice that index, absent from every preceding C_j (no exceptional p>=3, exponent>=6). Hence EVERY new mixed level introduces a fresh prime, despite ordered partition effects at p. Overlap between two factors is exact:
 gcd(C_i,C_j)=(p^gcd(F_i+F_(i-1), F_j+F_(j-1))+1)/4,
 by the odd-exponent Euclidean gcd identity (both numerators divisible by 4). The prime-specific counts can therefore be read directly from named indices, not from an lcm alone. Neményi's equal-prime lex formula is the special f_i=1 case.

Roots: [common carry splitting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md), [graded quotient vs physical tiling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/graded-quotient-versus-finite-coset-tiling.md), [Moore mixed support spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-marked-mixing-support-spectrum-and-fractional-trace.md). The result complements Cauchy's field/lex rank transition, Parmenides's prime-to-p law and Neményi's new-prime births; not a theorem about arbitrary tournament critical groups or Chan–Pak. No complexity or global shtuka conclusion is asserted.
