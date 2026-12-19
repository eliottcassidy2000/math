# Fourth-step Ferrers chambers and the missing sign layer

**Status:** proved for translated golden strips, local automaton states, and the indicated actual-prime examples. No uniform estimate on consecutive primes is inferred.

The starting points are the [golden companion carry chambers](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), the [physical Rule-90/tournament seam](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/research/rule90-tetrahedral-xor-tournament-dyadic-flat-seams.md), the [marked Gilbreath signs](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/research/gilbreath_actual_prime_two_wall_dyadic_signed_cancellation_20261214.md), and the [six-state twin-sandwich wheel](https://github.com/eliottcassidy2000/math/blob/35f75aaf04890b51c85fe5006577b9fea3b184db/research/weil-zeckendorf-twin-sandwich-six-state-carry-board.md).

## 1. Shortest chamber and a growing modulus

Let α=(√5−1)/2, B(x)=⌊α(x+1)⌋, θ_x={α(x+1)}. Reading B(x+j)−B(x) for offsets j in a finite set including 0 cuts the phase circle at −jα mod 1. Include all shifted endpoints when the observed quantities are neighboring differences. When the offsets have diameter H≥1, every open chamber has length at least **1/(3H)**. Indeed the separation of cuts with index difference h is at least ‖hα‖. For nearest integer k, (hα−k)(−hφ−k) is a nonzero integer, and |−hφ−k|≤√5h+1/2<3h. The same argument includes the chamber crossing zero. In particular H≤4^d gives length >4^(−d)/3. The statement applies to these explicit cuts, not to arbitrary non-affine carry boundaries.

Prescribe both x=r mod Q and B(x)=b mod Q. Write x=r+Qm and use u={αm+α(r+1)/Q}; then B(x) mod Q is floor(Qu) and θ_x={Qu}. An open chamber of length δ occupies an interval of length δ/Q in u (or two intervals if it crosses zero). A golden rotation hits any such interval within O(Q/δ) consecutive m's, uniformly in Q,r,b and the starting m. For a proof, take a Fibonacci convergent with denominator q between M/2 and M. Its first q orbit points are individually within 1/q of a translated grid of spacing 1/q, so a point lies in any interval longer than 3/q. Consequently every chamber is visited in every integer interval of length **O(Q² H)**, including as Q grows. This works for a named wheel phase as well as for any nonempty wheel mask (use any matching x residue). Quantitatively, a block of q rotation points counts any interval as q times its length plus O(1) by the same grid bound. Greedily splitting a block of M points into Fibonacci blocks gives O(log(2M)) discrepancy, uniform in Q. Thus on an x-interval of length X the joint count for any named (r,b) and phase chamber of length δ is Xδ/Q²+O(log(2X)). This is uniformly asymptotic when Q²H log(2X)=o(X). Neither estimate implies that a sifted window contains the named consecutive primes.

## 2. Fourth powers are enough for the low bit, not the comparison gates

On a row of absolute differences write u=2U+a,v=2V+b with a,b in {0,1}. The low bit of |u−v| is a XOR b. Its next bit is

    (U XOR V) XOR [a<b] XOR ((a XOR b) AND [u<v]),

with U,V reduced modulo two. Indeed subtraction borrows exactly if a<b, and negation changes the high bit exactly on odd residues. In row notation write D=1+S for forward neighboring XOR, p for the low bit, q for the next bit, and e for the two gate terms from the displayed formula. Then p'=Dp, q'=Dq+e over F₂:

    p_(t+4)=p_t+S⁴p_t,
    q_(t+4)=q_t+S⁴q_t+D³e_t+D²e_(t+1)+De_(t+2)+e_(t+3).

At every scale, D^(4^d)=1+S^(4^d); all binary depths compile via base-four digits, but the source terms are fed by the actual integer comparisons. The parity tape is the one-sided moving-frame version of Rule 90. There is a literal tournament-tiling carrier for each row: on labeled vertices v,0,…,m put a star at v and use the independent fundamental triangle coordinates (v,i,i+1), with their consecutive nonstar chords as named reads. Marking those triangles gives an even reversal tiling; XOR of adjacent named coordinates implements D. Two layers hold p and q. To implement the next true row one must also write e. Forgetting the chord names or comparison history is not justified by the tiling carrier.

Two consecutive-prime examples separate the fourth-step outputs at the second bit even when the entire starting half-gap tape agrees mod 4:

    primes 29,31,37,41,43,47:       half-gaps 1,3,2,1,2 -> fourth difference 1
    primes 283,293,307,311,313,317: half-gaps 5,7,2,1,2 -> fourth difference 3

Both initial words are 13212 mod 4 and all binary rows coincide. Even the first gate row agrees (0011). The second gate rows are 100 and 000; the last gate is 0 and 1 respectively. These data give a sharp negative test for decoding the high bit solely from the initial mod-4 word plus the first gate row or all the binary outputs. The gate formula was independently replayed on all 16,384 pairs u,v<128; the examples were found in a scan of consecutive odd primes below 30,000. A usable direction for prime runs is to bound the downstream sign-source sum, not to demand more samples of D^(4^d) alone.
