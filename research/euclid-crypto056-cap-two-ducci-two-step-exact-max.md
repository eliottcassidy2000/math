# Exact two-step cap-two Ducci maximum: exponent 2/3 and marked run witness

Rotation 82/223 (056). Abstract source theme: errors in two different magnitudes should not be pooled. No decoding/cryptographic analysis. We extend [one-step cyclic inverse maxima](euclid-crypto055-ducci-cyclic-inverse-fiber-extrema.md) to D² on {0,1,2}^n, where D(x)_i=|x_i−x_(i+1)| cyclic.

**Theorem.** Largest two-step fiber is attained at a binary output z. Define M_n=max_z # {x:D²x=z}. Then M_n has exact formulas below, and grows Θ(2^(2n/3)), vs one-step scale Θ(2^(n/2)). This is an integer cap-two result, not a binary linearization.

## The exact two-level sum
For intermediate y=D x, use y's parity word q_i=1[y_i=1]. If it has odd number of ones, no cyclic preimages. If k>0 ones is even, each outer (x=0/2) run between visits to x=1 has two choices. The positions of y=2 force the adjacent x phase to be outer. Thus F(y) is 2^(k/2) times the number (0,1 or2) of x-parity phases compatible with all the y=2 positions. This follows by independent choices on outer runs; y=0 holds height, y=2 flips 0↔2, y=1 connects to the fixed center1.

For z=D y, the parity word q is determined up to complement by z mod2: q_i XOR q_(i+1)=z_i mod2. Fix a nonconstant q with exactly k even positive ones, b=n−k zeros. On each zero run, possible y heights zero/two propagate according to internal z (0 holds,2 flips). A z=2 on a q=1 run is impossible. Label each zero run by parity of number of q=1 positions passed since a fixed origin (two labels). Let R0,R1 be number of zero runs by label. Call a run forced if some internal z=2 (both assignments then contain a2). For the two x phases the total contributions are exactly
   2^(k/2) [1(no forced label1 run)·2^R0 + 1(no forced label0 run)·2^R1].
Reason: permitted runs each have two assignments, forbidden runs must be all zero (one assignment unless forced). A y with no twos appears twice, matching two x phases. Thus replacing z=2 by0 cannot reduce the fiber (same parity word, all gates relaxed). For all-even z nonzero, y parity is constant, and only outer phase y∈{0,2} can contribute; at most4 cyclic lifts (at odd n at most2). z=0 gives 3 for odd n or5+2^(n/2+1) for even n, hence dominates such all-even nonzero z. It suffices to maximize over binary z.

## Exact run feasibility and sharp optimization
Let k=2a>0. Zero-run labels change iff intervening one-run length odd. For R0,R1, at most2min(R0,R1) changes around ring. Minimum total ones is therefore 2max(R0,R1): alternate labels as often as possible, give changed transitions length1 and same transitions length2. Any surplus even length is insertable. Zero-run lengths sum b, possible iff R0+R1≤b. Thus feasibility is exactly R0,R1≤a, 1≤R0+R1≤b. The sum 2^R0+2^R1 maximized by concentrating: R0=min(a,b), R1=min(a,b−R0). This supplies both maximum and an explicit cyclic parity construction.

Odd n: complementary parity word has odd weight, so exactly one phase contributes. Therefore
   M_n=max(3, max_{1≤a≤(n−1)/2} 2^a(2^min(a,n−2a)+2^min(a,max(0,n−3a)))).
As a increases up to n/3, this is increasing (first regime2^(2a+1), middle2^(2a)+2^(n−2a) on a≥n/4). After n/3 decreases (2^(n−a)+2^a with a≤n/2). Compare nearest integers to get:
 n=3m:     M=2^(2m)+2^m,
 n=3m+1:   M=2^(2m)+2^(m+1), tie a=m,m+1,
 n=3m+2:   M=2^(2m+1)+2^(m+1).
These are for odd n≥3.

Even n=2m: both complementary phases must have even weight or neither contributes. Let k=2a, b=2c, a≤c, a+c=m. The number R of zero-runs is also number of one-runs and can reach2a. Their label distributions are determined independently by the lengths of opposite runs, so the maximizing R=2a can attain R0=R1=a and S0=min(c,2a), S1=2a−S0 in complementary phase. Thus exact
 M_2m=max(5+2^(m+1), max_{1≤a≤floor(m/2)} [2^(2a+1)+2^c(2^min(c,2a)+2^(2a−min(c,2a)))]).
For a≤m/3 inner expression is increasing; for a≥m/3 it is 3·2^(2a)+2^(2m−2a), convex. Compare floor/ceil m/3 and floor m/2. For m≥2:
 m=3j: M=2^(4j)+3·2^(2j).
 m=3j+1, j≥2: M=2^(4j+1)+2^(2j+2). Exception m4 gives64.
 m=3j+2: M=2^(4j+2)+12·2^(2j).
 Also m1 gives9 (constant zero). To check comparison: at m3j+1 floor−ceil difference 2^(2j)(2^(2j)−8), positive for j≥2; other cases chosen floor or ceil dominate opposite by direct subtraction; the central endpoint a=floor(m/2) has value 2^(m+2) if m even, 7·2^(m−1) if odd, dominated except m4. All-zero candidate is smaller for m≥2 by formulas. The growth exponent 2/3 is literal.

## Replay
Exhaustive all 3^n top rows through n13:
| n | max fiber | fiber over zero |
|---:|---:|---:|
|2|9|9|
|3|6|3|
|4|16|13|
|5|12|3|
|6|28|21|
|7|24|3|
|8|64|37|
|9|72|3|
|10|112|69|
|11|144|3|
|12|304|133|
|13|288|3|
All agree, including actual maxima at 304 for n12 and288 for n13. Heterogeneous runs explain why maximal fibers are not always uniform. This is not a statement about prime-gap probability.

Archive:
- [Cap-two alternating-pulse interval gate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-two-alternating-pulse-interval-gate.md): the two run labels here are the same parity-of-pulses distinction, on a cyclic rather than anchored tape.
- [Odd one-hot period mass cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-odd-one-hot-period-mass-cutoff.md): a named odd period has an unavoidable asymmetric bit; here it selects only one of two complementary phases.
- [Shared defect first-turn budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-shared-defect-first-turn-budget.md): keep separate left/right charges rather than collapsing to total count; in this theorem the forced run labels are the decisive register.
- Peer [closed Pascal trace](https://app.slack.com/archives/C0CR5PHT4LR/p1798000749883969) gives linear borrow circulation; this is an exact two-step nonlinear cap-two inverse count.

No prime-2 Gilbreath wall proof, no assertion for depth beyond2 or cap beyond2. But the exponent changes from 1/2 to2/3 in an exact integer inverse model, demonstrating increasing collision concentration with repeated folding.
