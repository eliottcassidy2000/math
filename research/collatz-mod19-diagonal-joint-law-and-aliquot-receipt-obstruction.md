# A square-sum law inside the mod-19 seam, and the aliquot receipt obstruction

2026-12-16. This is about exact diagonals of the integer multiplication tables, not measurements of orbit descent.

## Nine wrapped diagonals, six independent phases

Use the [signed table seam](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md). Write M=19k=4y+ε, N=19(2k+ε), ε=±1, k≥11, and L=lcm(M,N)=19k(2k+ε). At the diagonal cell (a,a), equality in wrapped layer t means tL ≤ a² < tL+M, with a<M. These are genuine square-sum ports for the interval endpoints; having two equal cells does not mean two equal orbit vertices. For t=1,…,9 the upper endpoint is below M².

Write t=d h² with d squarefree. Along any infinite arithmetic progression of admissible k, the joint limiting distribution of the nine diagonal counts is obtained from **six independent uniform phases** U_d for d=1,2,3,5,6,7:
    
    C_t = floor(h U_d + sqrt(19/(8t))) − floor(h U_d).

Proof: the lower square-root endpoint is h sqrt(38d)(k+ε/4)+O(1/k), and the interval between the square-root endpoints has length sqrt(19/(8t))+O(1/k). Rounding at exact endpoints changes no limiting density. The six square roots have distinct squarefree parts (38,19,114,190,57,266), so they are rationally independent together with 1 by the character decomposition of their multiquadratic field. For each nonzero integer frequency, the average on any AP is a vanishing geometric sum. Equidistribution and the formula follow, including after any fixed congruence refinement.

Thus the 1/4/9 layers share one phase, 2/8 share another, and 3/5/6/7 each have their own. In particular layer 2 has two diagonals with density sqrt(19)/4−1, and layer 8 has one with density sqrt(19)/8. **Every** table with two layer-2 diagonals has a layer-8 diagonal, not just asymptotically: for the smallest layer-2 root a, (a+1)² is still in the window, so a²−2L < M−(2a+1) < M/4 by 2 sqrt(2L)>3M/4. Consequently (2a)² lies in the layer-8 window. This rules out treating the diagonals as independent just because a mod-19 quotient has been fixed.

The exact lower lip tL is more rigid than the window. The admissible signed table address forces L ≡3 or 7 mod 8. If tL is square for 1≤t≤9, its squarefree part restricts t to 3 or 7 (remove the square factors of t and use the modulo-8 condition, and use the odd 2-adic valuation for t=2,6,8). On the plus table at k=171, the seventh lip is exactly 2793², with k=19·3² and 2k+1=7·7². This is a square at a specified address, not a claim that the long-splice dyadic guard selects this particular table. Direct replay on the plus AP k≡2 mod 9, k≡3 mod 4, k<200000: 5556 cases, 499 double hits at layer 2, 3029 hits at layer 8, and zero violations. On all 49997 minus addresses in the range the counts are 4483, 27244 and zero.

The [20-step compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) is periodic, using separate dyadic forward and ternary reverse addresses. For any fixed ascent length and affine allowed seed parameter on the mod-19 seam, conditioning on any fixed finite set of these receipt outcomes refines that parameter to a finite union of APs. The phases above have the same joint law on every surviving AP. Thus a diagonal pattern supplies no limiting information beyond the seam about membership in this periodic compiler, even though it can strongly predict other diagonal patterns. This is a statement about varying the allowed starting parameter, not about following one orbit in time.

## What actually transfers to aliquot dynamics

The [signed aliquot archive](https://github.com/eliottcassidy2000/math/blob/eb5cee4bfc2f945c819b610181c8eb2ad06f945d/05-knowledge/results/aliquot_reflection_six_golden_rails_20261206/replay.js) already marks the odd core 5 via 2n−s(n)=3·2^a+6 for n=5·2^a and keeps the signed clocks separately. For any fixed odd core m, put A=2σ(m)−m and B=σ(m), with σ now the sum of all divisors. Then

    s(2^a m)=A·2^a−B.

A valid reverse receipt on that sheet consists of the guard A | (z+B) and the test that (z+B)/A is a positive power of two (including 1). The height decision is (A−m)2^a < B. This explains the old affine formula without mistaking a congruence for an actual incoming edge. Equivalently the factor-pair cells of the hyperbola ab=n give σ(n): sum a+b over a<b pairs and count the diagonal a=b just once. Inside a wrapped table layer, one sees only factor pairs with both entries <M. The full divisor sum is not implicit in that trimmed diagram.

In fact no fixed finite residue partition can decide first aliquot descent even on **one reduced residue class**. For every modulus Q and class r coprime to Q, primes p≡r give s(p)=1 by Dirichlet. Choose a squarefree A₀ coprime to Q with σ(A₀)/A₀>2, possible since the reciprocals of primes outside any finite set diverge. By CRT there are infinitely many n≡r mod Q divisible by A₀. On these σ(n)/n≥σ(A₀)/A₀>2, since the local factors of σ(n)/n increase with each prime exponent. Thus s(n)>n on the same class. The dyadic–ternary Collatz construction transfers as a way to keep guarded exact receipts, not as a global periodic aliquot decision. See also [Pollack–Pomerance on divisor-sum dynamics](https://math.dartmouth.edu/~carlp/btran10.pdf).

Finally, the signed shortcut has the fixed point −1 and the cycle −5→−7→−10→−5 from that archive. The latter is the fixed center −5 of the affine word 110 transported to the positive sheet: x+5 scales by 9/8. The table translation changes that center to −19, which explains why the mod-19 alias can survive the full ascent even while the signed center/carry and the actual integer addresses are different. None of these finite receipts prove global descent.
