# Γ=99 on the first 25 primes: an exact overlapping-detour certificate

**Result.** Keep *every* square-sum edge on the first 25 primes and add just three named edges. The graph is triangle-free and has a maximum cut whose shortest odd detours are **5,5,7**, exactly Γ=99. The third detour uses the actual prime square-sum rails 47–2–23, whose root labels are 7 and 5. A 16-prime subgraph certifies optimality. This gives an arithmetic realization of the [overlapping cut ledger](../erdos23_overlapping_theta_cut_ledger_20261201/README.md), not a coincidence of vertex labels.

## 1. Put the three defects on the prime graph

Let B be the square-sum graph on primes p₁,…,p₂₅. It is bipartite: an even square sum of two odd primes joins 1 and 3 mod 4, while any square-sum neighbor of 2 is 7 mod 8, so 2 belongs on the side of 1 mod 4. The verifier enumerates 24 edges and a 22-site component through 2, of cycle rank three (the remaining three sites are isolated). Its first four neighbors of 2 are 7,23,47,79, using roots 3,5,7,9. The 26th prime 101 simply joins isolated 43 by the square 144.

Add exactly these three nonsquare edges; on the indicated cut they are all defects:

| Defect edge | Shortest crossing path | Odd circuit length |
|---|---|---:|
| 11–79 | 11–53–47–2–79 | 5 |
| 23–71 | 23–2–7–29–71 | 5 |
| 59–83 | 59–41–23–2–47–17–83 | 7 |

The six tips are distinct. The three edges do not create a triangle: a triangle using one of them would need a B-path of length two, and a triangle cannot use two of them since they are pairwise disjoint. The 16-site certificate uses the crossing 6-cycle
`2–23–13–3–97–47–2`
and the six private tails visible in the table, allowing the zero-length tail at 23. Between the three roots 47,2,23 the short core arcs have lengths 1,1,2. The third passes through both previous arcs. In this certificate these shortest paths are unique. In the full prime graph BFS verifies that no extra crossing edge shortens any of the three distances.

To prove the cut optimal, compare it to any sign change on a subset of vertices. A newly cut defect whose roots are not separated can be charged to the first change of sign on one of its own private tails. No other defect uses that tail. All other newly cut defects are covered by the roots' triangle of demand pairs: at most two roots-pairs cross any change, while a nonconstant change on the core costs at least two edges of the cycle. This already proves optimality on the 16-prime certificate, and adding back the other square-sum edges can only strengthen it because they are all cut. Thus the full graph has 24 crossing edges and exactly three uncut edges at this optimum.

This is a different use of the first 25 primes from the [earlier 25/32 square-sum Fano chart](../square_sum_25_32_fano_cut_bridge_20261130/README.md): there the population was the integers up to 25 or 32, here the population is the first 25 primes.

## 2. Why 97 and the two square rails meet exactly here

The 25th prime is 97 and the 26th is 101; Γ=99 lies between them. The only sum of two primes giving 99 is 2+97, by parity. But **do not add 2–97 as one of the defects**: the two square-sum edges 2–47 and 47–97 would immediately make a triangle, and its crossing distance is two, not four or six.

There is a general identity behind this. For odd integers a≥5 and b=a+2, put
$$
p=a^2-2,\quad q=b^2-2,\quad r=2a^2+b^2-2.
$$
Then q+r=(a+b)² because (a−b)²=4. Meanwhile p+r=(2a+1)²−1 and p+q≡2 mod 4. The other sum 2+r=2a²+b²≡3 mod 8 cannot be square. Thus whenever p,q,r are prime we get the **induced square-sum path p–2–q–r**. The extra edge 2–r is precisely the proposed Γ-sum contact and closes a triangle. The path uses root labels a,b,a+b. In the first case a=5 this is 23–2–47–97 with roots 5,7,12; 23+97 misses 11² by one. Both 23 and 47 are in the earlier [Ogg-prime square-sum branch chart](../collatz48_ogg_carries_hoffs_ten_20261130/README.md), whereas 97 is not.

The three-polynomial prime pattern is admissible, but infinitude is not proved. For odd a there is no obstruction at 2; at 3 take a=0 mod 3; at 5 the equation a²=2 has no solution and the third quadratic has nonsquare discriminant −8. Every prime at least 7 sees at most six excluded residues. The next successful a after 5 is 27, with p,q,r=727,839,2297; the verifier checks all eight successful a≤1000.

## 3. The two occurrences of 24 are path transport and headcount

An edge of square root k transports a site t by the reflection R_k(t)=k²−t. Composing an even number of these maps gives translation by the alternating sum of the squares; cf. the prior mod-48 chart. The directed path from 83 to 59 has root word
`10,8,7,5,8,10`.
Its outer pairs cancel in the alternating sum, leaving 25−49=−24. This is an exact **24 transport** on actual prime sites, not a claim that the number 24 determines the graph. The other two defect endpoints differ by 68 and 48; the 48 and 24 are not the same contact modulo a finer modulus. More generally an even root word (u,v,b,a,v,u) has transport a²−b²=−4(a+1) when b=a+2. Separately the first-25 prime graph has 24 square edges; that headcount is a different observable from the signed transport.

## 4. Three-square representations, the 2–3–11 factorization, and sharp orders

With unit weights, every defect contributes an odd square of at least 25. Since odd squares are 1 mod 8, Γ=99 forces exactly three defects, and the only permitted triple is 5,5,7. Including lengths below girth five, the full positive odd-square list is
$$
99=1^2+7^2+7^2=3^2+3^2+9^2=5^2+5^2+7^2.
$$
One can see the three outcomes in the norm N(x+ys)=x²+2y² with s²=−2: 3=(1+s)(1−s) and 11=(3+s)(3−s). The three products 3(3+s), (1+s)²(3+s), and (1+s)²(3−s) give 9+3s, −7+5s, and 1+7s, respectively. The girth condition deletes the first and last of these norm patterns. This is a concrete factorization reading of {2,3,11}, distinguished from the prior odd-square bracket criterion.

The [unicyclic edge ledger](../erdos23_overlapping_theta_cut_ledger_20261201/README.md) gives a sharper order result for the Γ=99 signature: the sum of crossing distances is 14, so N≥14 when the crossing graph is connected and unicyclic. Equality is attained by a square with roots 0,1,2, private tails of lengths (1,2) for each consecutive pair and (2,2) for the outside pair. There are two tied shortest routes on the core for the last pair. If the three projected arcs form a **strictly shortest nested overlap** (two consecutive subarcs and their union, shorter than the reverse way around the cycle), the cycle arc load is twice the long arc length and at most m−2. Thus N≥16 in that grammar, attained by the 16-prime certificate above.

This generalizes independently of primality. For any prescribed even distances d₁,d₂,d₃≥4, use roots 0,1,2 of a square (ties allowed) or of a six-cycle (strict nesting), with arc lengths 1,1,2. Take private tails with respective total lengths d₁−1,d₂−1,d₃−2, and add the tip pairs. The same cut argument proves optimality and the same lower bounds show that the sharp orders in the unicyclic and strictly nested grammars respectively are d₁+d₂+d₃ and d₁+d₂+d₃+2. For d₁=d₂=a−1,d₃=a+1 this realizes Γ=2a²+(a+2)² for every odd a≥5 without a prime hypothesis. What remains arithmetic is putting such a construction into the square-sum graph on primes at new a.

Run `python3 verify.py` for the exact prime graph, finite prime screen, shortest paths, and independent exhaustive MaxCut checks on both the 16- and 14-site certificates. Data are in `certificate.json`.
