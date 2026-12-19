# Exact first-image growth for every Gilbreath height cap

Extend [Hilbert's first-image automaton](https://github.com/eliottcassidy2000/math/blob/1f26cf412aa952849043eb0f0ac285d08e5e3f34/research/gilbreath-fixed-synchronizer-exact-first-image-width-twelve.md) from cap 3 to all integer caps H≥2. Under the first constant-one boundary push, with previous output b, the next output a can be any integer in [0,max(b,H−b)]. Let I_n(H) be the count of first images of old strips of length n; start the automaton at b=1. Then I_n(H)=Theta_H(lambda_H^n), and the growth factor is explicit:

* H=2k+1: lambda_H=1/(1−2^(−1/(k+1))).
* H=2k: lambda_H=1/(1−rho), where rho is the unique root in (0,1) of rho^k(1+rho)=1.

The same growth holds after deleting all 2^n binary outputs. In particular cap 64 gives a factor about **47.385520**, not 65. As H grows the ratio lambda_H/(H+1) tends to 1/(2 log 2), about 0.72135.

## Proof and exact count

The set of next symbols depends on r=min(b,H−b), so quotient by pairs {s,H−s}, indexed by 0≤s≤k. Their low representative is always permitted. The high representative is permitted iff s≥r, and in the even-cap center there is only one representative. The reduced matrix B therefore has entries 1+1_{s≥r}, except for the even-cap center column, which is all ones. Exact counting uses (B^n 1)_1, with each low/high choice counted once. Multiplying by B uses a total sum and a suffix sum, so O(H) integer additions suffice per step.

A positive right eigenvector has entries v_r=rho^r. To see this, subtract row r+1 from row r of the eigenvector equation: lambda(v_r−v_(r+1))=v_r for r<k. This also shows every nonzero eigenvalue obeys the geometric law, since its eigenvector must have v_0 nonzero. In row zero, when H is odd, substitute v and divide by lambda=1/(1−rho) to obtain 1=2(1−rho^(k+1)). When H is even, obtain 1=2(1−rho^k)+(1−rho)rho^k. The row differences and row zero together imply all rows. In each case the displayed scalar equation has a unique root in (0,1), and the resulting vector has positive coordinates. Bounding the all-ones vector both above and below by multiples of v proves the growth rate directly. The asymptotic ratio follows from rho→1 and −log rho~1−rho, using k(−log rho)→log 2 in either parity. All binary words occur; their count grows as 2^n, strictly slower than lambda_H at H≥2.

Spot checks of the full and paired transfer counts at every width 0 through 11 for caps 2–8, 16 and 64 agreed exactly. For H=3 the formula recovers 2+sqrt(2) and I_12=2,141,504 (2,137,408 after removing binary words). For H=4 it gives 4.07959562; for H=2 it gives the square of the golden ratio.

[Exact versus partial reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes the reachable first-image word from the Cartesian box; [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) retains the high/low multiplicities even when pairing equal future states; [local/global update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) turns the compatibility inequalities into a small matrix. This estimates census size, not the worst cooling time or the actual-prime guard.
