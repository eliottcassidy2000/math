# 076: Composite carousel leading-monomial decoder has at most the 3-versus-9 ambiguity per step

Scope: [000076-merkle-puzzles-from-3sum-apsp](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000076-merkle-puzzles-from-3sum-apsp) is cryptographic; manifest only inspected. Independent recursive tournament topology extending [075](https://github.com/eliottcassidy2000/math/commit/cc83fc85a81df5c42a4ec6385cc59881fcd15198).

For arbitrary ODD carousel sizes a_i≥3 (not necessarily prime), define radix r(a)=(a+1)/2. Starting from fixed B=t, leading degree and coefficient give P=(D+1)/2=∏r(a_i), L=∏ a_i^{P_i}, P_i=∏_{j<i}r(a_j). Given (P,L), there is an exact backwards decoder with at most TWO possible innermost types at each step. If two candidates exist they MUST be 3 and9. Thus the prime-vs-prime-power distinction is the unique local ambiguity in this topological readout. Such candidates may still fail at later steps; no claim all candidates extend or that collision words actually share both P,L.

## Decoder proof
For each prime p, write E_p=v_p(L). If the actual last size is n, put s=P/r(n). Its contribution to E_p is exactly s v_p(n). The preceding weighted exponents satisfy
0≤ E_p−s v_p(n) ≤ 2(s−1)/(p−1) < s,
because for any odd a and p≥3, a−1≥(p−1) v_p(a) (from a≥p^{v_p(a)}), and the sum of preceding (r(a_i)−1)P_i telescopes to s−1. Hence
v_p(n)=floor(E_p/s).
Enumerate divisors r≥2 of P, set n=2r−1,s=P/r, and retain n iff n=∏ p^{floor(E_p/s)}. Any actual final n is retained. Conversely a retained n gives nonnegative remainder E'_p=E_p−s v_p(n), P'=s; recurse. When P=1, accept exactly if every remaining E_p=0. This exhausts all valid words by the exact forward recurrence, even if there is branching.

Suppose two distinct candidates a>b. Their corresponding s_a<s_b, so the floor rule implies b divides a; since both odd, a≥3b. Put ρ=s_b/s_a=(a+1)/(b+1)≥5/2. For every prime dividing b we also have v_p(a)=floor(E_p/s_a)≥floor(ρ v_p(b))≥floor(ρ) v_p(b), hence a≥b^{floor ρ}. If floor ρ=2, then a<3(b+1)−1, impossible for odd b≥5. For b=3, the only odd multiple with these bounds is a=9. If floorρ=k≥3, then a<(k+1)(b+1)−1<b^k for b≥3, by elementary geometric growth, impossible. Thus any two candidate sizes must be exactly {3,9}; a third is impossible.

Concrete ambiguity exists in the local test: P=10,E3=5 has candidates3 and9 (with s=5 and2). Recursion selects only a valid full word; e.g. the (outer3,inner9) word gives these top statistics while the alternate branch fails. This illustrates why a scalar candidate is not yet the terminal decoder's actual answer.

## Degree cannot just be discarded for composites
Exact collision of leading coefficient alone:
outer-to-inner words [3,3,3,3,5] and [3,3,5,15] both have L=3^15·5^16, but P=48 vs96, and total layer vertex products405 vs675. The telescoping prime identity of 075 fails here because the prime valuations lose the composite base factor's additive radix cost. Exhaustive check of 271,452 ordered words of lengths1..5 on odd sizes3..25: 270,296 distinct L vectors; all 271,452 distinct pairs (P,L). This finite check is not proof of arbitrary all-length injectivity but supports pursuing the 3/9 residual decision.

## Dictionary
The 3/9 ambiguity is a genuine prime-square microcosm in the recursive A000568 family reader. Three old roots: cyclic9 vs elementary F3² tournament marks, Zeckendorf mixed-radix staircase, and automorphism-tower prime-factor clocks. The peer's canonical module recovery already reads arbitrary odd-carousel words from the tournament itself; this result isolates exactly what the MUCH smaller top Betti register can confuse locally. No cryptographic inference or full A000568 formula.
