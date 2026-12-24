# Every finite 4/5 carry path lifts to positive integer strands

The [branching eleven-step carry graph](https://github.com/eliottcassidy2000/math/blob/49d348cc47719edc6fc1a205e2f9659e9f85057d/research/lagrange-plasma-eleven-step-branching-carry-counterexample.md) has a genuine 4/5 alphabet. Here the question is different: how many actual positive pairs realize its finite prefixes?

**Result.** Every finite concatenation of A and B lifts to an infinite arithmetic progression of positive integer starting pairs on the marked affine line. If X counts consecutive integer parameters on that line, the number of pairs completing enough loops to cover B=floor(log_Q X)−4 macro blocks is **Θ(X^s)**, where Q=2048 and s solves 2^(-44s)+2^(-55s)=1 (s≈0.0202891). The upper bound applies also to infinite-lift candidates. The lower bound concerns only the stated finite deadline. It cannot be passed to the infinite intersection.

## Exact physical lifting

On the displayed ratio use p=50874864381384696707072 and q=4403985211754027018563. The normalized plus and minus starts are x=128w−17, y=128v+17, with the fixed root carry qv−pw=k. Since p and q are coprime and q is odd, the integer line has an affine parameter t, with w=w_*+q t and v=v_*+p t. For sufficiently large t both ordinary starts are positive. The designated prefix of L macro blocks forces w into one class mod Q^L by the odd-slope prefix bijection. Thus there is exactly one class of t modulo Q^L.

There is no hidden additional test for the minus strand. The labelled path itself has integer carries k_i. The two affine recurrences give qv_i−pw_i=k_i at every depth. Since q is a 2-adic unit and w_i is integral by its prescribed prefix, v_i is 2-adically integral at every boundary. Its rational affine value has a power-of-two denominator (it came from the initial integer v), so it is an ordinary integer. The residue test for the minus macro then gives the designated shortcut parities, and positivity follows from the ordinary minus map at positive inputs. This proves sufficiency, not merely compatibility modulo one prime.

Since the plus words start with different digits, two incomparable loop prefixes cannot share a parameter. This is the ordinary-integer analogue of the dyadic cylinder separation, now with actual pairs and exact strides.

## First-cover frontier and the count

For B>=1 take the shortest complete loop prefix with at least B macro blocks. Each such prefix has length L between B and B+4; they form a prefix-free frontier. Let F(B) be their total parameter density, with F(B)=1 for B<=0. The two choices give the **exact** recurrence
```
    F(B)=Q^(-4)F(B−4)+Q^(-5)F(B−5).
```
Equivalently C(B)=Q^(B+4)F(B) counts actual accepted t parameters in any complete interval of length Q^(B+4), and obeys C(B)=C(B−4)+C(B−5), with C(B)=Q^(B+4) for −4<=B<=0. For example C(1)=2049, C(2)=4196352, C(3)=8594128896. These whole-period counts apply above the positivity threshold, modulo argument immaterial.

Let lambda>1 solve lambda^(-4)+lambda^(-5)=1. The recurrence gives C(B)=Θ(lambda^B); elementary proof: divide by lambda^B and induct using the convex weights lambda^(-4), lambda^(-5), which preserve the minimum and maximum initial ratios. Therefore F(B)=Θ((lambda/Q)^B). Take B=floor(log_Q X)−4. Every progression at the frontier has modulus Q^L<=X, so its count in any X consecutive admissible t values is between X/(2Q^L) and 2X/Q^L. Sum the disjoint counts to get Θ(X F(B))=Θ(X^(log_Q lambda)). This establishes the sharp critical-horizon exponent, not an asymptotic for a fixed ordinary start.

Random Plasma draw: [critical time, L1–60](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/critical_time.tex#L1-L60) uses the binary-height cutoff with an odd-return clock. Our critical scale instead comes from the exact CRT period of the physical prefix, not a fair-walk premise. Three archive reads: [literal tournament Collatz tape](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session172_memory_dynamics_20261103/collatz/NOTE.md#L30-L55) retains named cylinders, [runner overlap defect](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/runner/result.md#L23-L53) prices failure of disjointness, and [torus-knot finite transport](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/knots/NOTE.md#L50-L75) separates an allowed algebraic label from the full transport. No topology or limiting density of infinite lifts is implied. [Kaczynski's canonical graft inverse](https://github.com/eliottcassidy2000/each-problem/commit/7fe378a779208f6ab5313a8179adb28150667deb) is the structural parallel: a recoverable integer prefix is not an arbitrary history inferred from one scalar.
