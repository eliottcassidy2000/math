# Native Collatz derivative laws from integer carries

For a fixed nonzero *output* edit s, choose a uniform parity address y and compare its decoded addresses at y and y xor s. At precision h≥bit_length(s) let C_h(s) be the collision probability between two independent samples of that decoded XOR. The total 2^h p_h is the sum of C_h(s) over all s including zero: reversing a retained input/output parallelogram preserves its count. The individual directional laws do depend on which way one reads the map. [Forward finite edits and the reverse equal-weight test](TAIL-EDITS.md) · [Random-tree benchmark](RANDOM-TREE.md)

**PROVED.** Each fixed nonzero s has a rational generating function for C_h(s) as h varies. Its limiting collision mass is positive exactly when some equal-weight parity-prefix pair has the integral-offset property below. Convergence to the limit is exponential, with constants depending on s. For the lowest-bit edit the exact rate is (1+√17)/8. More generally, for every fixed α<1, *all odd-valued edits* 1≤s<2^(αh) have collision probability exponentially larger than the corresponding Haar-random-tree mean. This establishes a difference on exponentially many individual directions; the asymptotic coefficient of the total 2^h p_h/h remains open.

## The lowest bit has a Fibonacci law

Write Φ=Q⁻¹ on the 2-adic integers. The two inverse parity branches give Φ(2z)=2Φ(z) and Φ(2z+1)=(2Φ(z)−1)/3. Consequently the two decoded addresses for a lowest-bit flip can be written 2(3u+2) and 2u+1, with u Haar uniform. Their XOR is 1+2Y, where Y=u xor (3u+2).

In binary multiplication the incoming carry starts at c₀=2 and updates to floor((3u_i+c_i)/2), where u_i is the next fair binary digit. The i-th digit of Y equals the parity of c_i. Both even carry states 0,2 lead to either parity equiprobably. The only odd state 1 sends both possible inputs to even states. Thus Y starts with 0, follows 0 → 0 or 1 with equal probabilities, and 1 → 0 with certainty. The support through h address bits has exactly F_h elements, with F₁=F₂=1. It consists of exactly the allowed strings with no adjacent ones in Y.

For two independent instances the substochastic transition matrix on matching 0,1 digits is [[1/4,1/4],[1,0]]. Hence C₂(1)=1, C₃(1)=1/2 and C_(h+2)(1)=(C_(h+1)(1)+C_h(1))/4 for h≥2. In particular C_h(1) is asymptotic to a positive constant times ((1+√17)/8)^h. The random-tree mean at this direction is 2h/2^h. The lack of consecutive ones gives a mechanism for the difference.

## Every fixed edit has a finite carry automaton

Put r=bit_length(s). For each r-bit parity prefix w let x_w be the decoded residue in [0,2^r), m_w its odd-step count and t_w=T^r(x_w). Given a common parity tail above w and v=w xor s, its decoded value z is Haar uniform. The high decoded input above x_w is H_w=(z−t_w)/3^m_w. This follows by applying r accelerated branches on a fixed low input cylinder.

Give the pair the orientation m_w≥m_v. Then H_w is Haar and H_v=A H_w+C, where

    A = 3^(m_w−m_v),           C = (t_w−t_v)/3^m_v.

The low decoded XOR is x_w xor x_v. Its higher bits therefore have the law X xor (A X+C), with X a fresh Haar integer. There are 2^(r−1) equiprobable unordered prefix pairs. The offset C is a rational 2-adic integer, so its binary digits c_i are eventually periodic.

For a given (A,C), start a carry at u=0. At step i the observed difference bit is (u+c_i) mod 2, and a fair input bit b updates the carry to floor((A b+c_i+u)/2). The carry stays in [0,A]. To compare two prefix pairs, first require equal low XORs, then run their two carry automata on independent bits, keeping transitions only while their observed bits agree. The eventual phases of the two offset digit sequences form a finite joint clock. This is a finite rational matrix calculation, including any finite preperiod. Summing over prefix pairs proves rationality of the generating function. The finite collision probabilities decrease to the probability of an exact infinite collision. In a rational linear recurrence for a convergent sequence, all contributions of characteristic roots on or outside the unit circle vanish except for the constant limit. The remaining polynomial-times-exponential terms are bounded by an exponential with rate slightly below 1.

For completeness the only atoms in any one prefix-pair component occur for A=1 and C an ordinary integer, and then the whole component is atomic. To see necessity, prescribe an arbitrary *infinite or finite* output-difference mask m. In the equation AX+C=X xor m, independent bits X_i have rational coefficients 2^i(A−1+2m_i), from X xor m = X+m−2(X and m). Infinitely many nonzero coefficients imply atomlessness: condition on every bit except any n with nonzero coefficients, flipping chosen bits when necessary so their coefficients have positive rational signs. Subsets with equal rational sum form an antichain, hence have mass at most binomial(n,floor(n/2))/2^n by Sperner's theorem. Equality of finite rational sums is the same in the reals and in the 2-adics. Let n increase. Since A is positive, finitely many nonzero coefficients require A=1 and m of finite support. Such an event requires C an ordinary integer. Conversely adding a fixed integer to a Haar 2-adic integer changes only finitely many high bits almost surely. Finite mixtures give the claimed positivity criterion. In particular an edit of odd Hamming weight has zero limiting collision, with the explicit non-Haar rate above for s=1.

## A uniform lower bound along moving directions

For A=1 or 3 and a block B=256, split two independent input streams into eight-bit blocks. For an integer block offset b in [0,B) count the low inputs x in [0,B) by their pair

    (x xor ((Ax+b) mod B), floor((Ax+b)/B)).

Let K_A be the minimum over b of the sum of the squared bucket sizes. **FINITE-EXACT:** K₁=1606 and K₃=412, by the B² input/offset pairs for each multiplier. Matching this pair for the two streams makes both their low observed XOR and their carry into the next block agree. Conditional on any such match, their fresh high inputs are independent, and the effective common offset for the next block is the high part of C plus this carry. Thus for *every* 2-adic C, an n-bit derivative X xor (AX+C) has collision probability at least

    (K_A / 256²)^floor(n/8) · 2^−(n mod 8).

For the remainder we may require the two inputs to agree. This argument is uniform in all unobserved higher digits of C. Write θ=(412/256²)^(1/8)=0.530642659…; the bound is at least c θ^n with an absolute c>0 for both slopes.

Let the edit s have weight w and bit length r. For a random r-bit parity prefix, the absolute weight difference between it and its s-edit is the absolute value of w−2J with J binomial(w,1/2). With probability at least 1/(w+1) this difference is 0 for even w or 1 for odd w, by the central binomial coefficient. These balanced pairs have A=1 or 3. Require two independent parity addresses to use the same such unordered pair. Its probability is at least 2^(1−r)/(w+1). Applying the carry-block bound on the h−r high bits proves

    C_h(s) ≥ c · 2^(1−r) θ^(h−r)/(w+1).

For odd-valued s the corresponding random-tree mean is 2h/2^h, so the ratio is at least c(2θ)^(h−r)/(h(w+1)). This is exponentially large uniformly whenever r≤αh with fixed α<1. For arbitrary valuation k the Haar mean is 2^(k+1−h)(1+(h−1−k)/2^k); the same comparison is exponential whenever (h−r)log₂(2θ)−k grows linearly in h. For the moving single edit 2^k this holds, for example, for every k/h≤α<0.07903.

The lower bound compares each direction against its own Haar mean. The directional contributions in this range need not carry a positive fraction of the full energy. A proof of a different total coefficient would also need control of the other directions and their weights.

**Reproduce** from the repository root:

    python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_inverse_derivatives.py

The replay compares the carry automata to independent inverse permutations at depths 1 through 9 for masks up to 15, checks the Fibonacci support and recurrence through depth 12, and enumerates the uniform eight-bit block bounds. [Carry replay](check_inverse_derivatives.py)
