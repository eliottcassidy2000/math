# The lag-two Rule 30 clock has exact Fibonacci zero-error capacity

The [lag-two compatibility test](https://github.com/eliottcassidy2000/math/commit/190746b82e3f0d4a0c05aa1105d670ae55f112b7) is a finite channel: prescribe a right time word V of length w, and read a compatible left word U of the same length. The support consists of exactly those U with U_t=1−V_(t+1) whenever V_t=1 and t<w−1; the other coordinates are free. Under fair input the output is uniform on that support. A zero-error code is a set of right words whose left supports are pairwise disjoint.

**Theorem.** The largest code has F_(w+1) messages, with F_1=F_2=1. In particular its zero-error rate is log_2(phi) bits per time step. A code reaching the bound uses the right words starting in one with no consecutive zeros. More precisely, if each chosen V has at most b zeros *before its last bit*, then for w>=3 the exact maximum is

    sum_(j=0)^b [ binom(w−1−j,j) + binom(w−2−j,j) ],

with out-of-range binomial terms zero. The budget is exactly the one that sets the dimer rate floor 2^(−1−b) whenever an edge is allowed.

**Upper bound by a transversal.** For every V choose one of its compatible left strings: place a one exactly at drops V_t=1,V_(t+1)=0, and put zero at all other sites, including the last. The ones cannot touch. Thus these representatives live in the independent sets of a path of length w−1, of size F_(w+1). Any two right words with the same representative have a common allowed output, so every disjoint-support code has at most this many words. Under the zero budget, the representative has at most b ones before the last eligible drop position, since each such drop ends at a zero before the last bit. Split the path-independent sets by whether that last eligible position is occupied, giving the two binomial terms above.

**Construction and exact decoding.** Given any left word U and known initial V_0=1, update

    if V_t=1: V_(t+1)=1−U_t;
    if V_t=0: V_(t+1)=1.

This produces the unique compatible V starting in one with no consecutive zeros. Therefore their left supports partition all possible outputs, despite each support having a different size. Every admissible drop mask of a codeword corresponds to its complete zero set shifted back one step, and every independent drop mask occurs. Restricting to the required zero budget attains the same upper bound. This gives an actual Fibonacci (no-adjacent-marks) decoding rule, not just a count.

The full channel with a uniform right word has (w−1)/2 bits of Shannon mutual information: conditional left entropy is 1+z(V), and the marginal left word is uniform. This is a different read from the optimized zero-error code, and leaves room for richer finite-bank dimer graphs when supports are allowed to overlap.


## Allowing errors does not increase the capacity

The same Fibonacci quantity M is the exact Shannon capacity in message units: the maximum mutual information is log_2 M even if arbitrary input distributions and nonzero decoding error are allowed over independent uses. This also holds under the zero budget b. In fact an M-to-M optimal zero-error code coexists with a strong one-shot converse: for N equiprobable messages sent through the word channel with arbitrary randomized encodings, success is at most min(1,M/N).

For any right word V and any allowed output U, let V_c be the canonical no-adjacent-zero read from U. Each zero of V_c before the last bit arose from a forced canonical drop at some time t<=w−3, hence U_t=1. Charge that drop to a zero of the original V at t if V_t=0, or at t+1 if V_t=1 (U_t=1 then forces V_(t+1)=0). This charge is injective: a collision would require adjacent canonical drops, which are impossible. Its targets are all before the last bit. Therefore z(V_c)<=z(V) pointwise, not just in expectation.

Let Q choose a canonical cell uniformly among the M available cells and then a uniform output within that cell. Every output in the support of an allowed input V lies in an available canonical cell by the preceding inequality. Moreover

    Pr(U | V) = 2^(−1−z(V))
              <= 2^(−1−z(V_c)) = M Q(U).

This likelihood domination gives D(Pr(.|V)||Q)<=log_2 M, so averaging and subtracting the nonnegative D(output distribution||Q) bounds mutual information. Uniform use of the disjoint canonical cells attains the bound. For the one-shot converse, sum this pointwise bound over the guessed message's output events (or its randomized guessing weights), then divide by N. The same domination tensorizes over independent uses.

Thus no-adjacent-zero words do not merely give a good Fibonacci packing. Their disjoint cells furnish the optimal comparison measure for the entire noisy channel, with the same exact budget refinement.
