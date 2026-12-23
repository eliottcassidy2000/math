# Rule90 odd ancestry is a full parity-word encoding, not the causal influence support

Ordered session 119 (the final directory of the cyclic lap). [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000119-low-degree-dealers-exponential-shares/README.md). Independent cellular automata / Gilbreath.

Session 118 found the exact odd-path charge recursion. One must distinguish the path's named source from the source coordinates which actually influence the output parity. The following is exact at EVERY depth t and makes the 27/127 contrast literal.

## Odd path versus parity word: bijection

Take a binary row b₀,…,b_t, triangular Rule90 in adjacent-difference coordinates (child XOR of parents). Condition the single depth-t cell to be odd. At each step exactly one of its two parents is odd, producing a unique backward path of t left/right choices.

**The 2^t binary words with odd output correspond bijectively to the 2^t paths.** Indeed prescribe a path, with chosen position j_k at row k, j_t=0, j_(k−1)∈{j_k,j_k+1}. Requiring every chosen cell odd is a linear system of t+1 equations in t+1 input bits. Their coefficient polynomials over F₂ are
X^(j_k)(1+X)^k, k=0,…,t.
They have distinct exact valuations k at X+1 (since X is a unit there), so are linearly independent: in a nonempty linear combination the term with smallest valuation cannot cancel. They span all degree≤t polynomials. Hence the prescribed odd values have a unique solution; its sibling cells are automatically even by XOR. Conversely any odd-output input determines its unique path.

For independent fair input bits conditional on odd output, every path is therefore equally likely. The t step choices are independent fair bits; endpoint index J has Bin(t,1/2) distribution. A full named path retains exactly t bits, not just one marked ancestor. An endpoint alone retains only a binomially distributed index, rejecting any assumption that a single marked source represents the whole cone.

## The causal-influence gap and the 27/127 rails

Input coordinate j changes output parity when toggled iff binom(t,j) is odd. By Lucas's binary criterion this is iff j is a bit-submask of t. The probability that the actual chosen odd-path source is a causal parity-influence coordinate is therefore

**P_t=2^(−t) Σ_{j bit-submask of t} binom(t,j).**

At t=2^s−1 every index influences, P_t=1. At t=2^s only the two extremes influence, P_t=2^(1−2^s), although the unique odd ancestry still exists for every odd output and is overwhelmingly interior.

Exact examples:
* t=27: P_t=221753/524288≈0.4229602814 (bit2 is the forbidden submask coordinate);
* t=31,127: P_t=1;
* t=32: P_t=2^−31;
* t=128: P_t=2^−127.

These are probabilities in the fair parity model, NOT assumptions about prime gaps or the prime-2 wall.

## The same distinction in the integer absolute-difference dynamics

For any fixed initial nonnegative integer row a with max≤H, add a nonnegative parameter λ to just source j. For λ>2^t H, the depth-t output is exactly c+ε λ, with ε=binom(t,j) mod2 (and c an integer depending on a,j,t). Proof: at level k maintain each entry in the form c_i+ε_i λ with ε_i∈{0,1} and |c_i|≤2^k H. If adjacent slopes agree, absolute difference cancels λ; if different, the λ term dictates sign because λ>2^(k+1)H. The next slope is |ε_i−ε_(i+1)|, i.e. XOR, and intercept bound doubles. Induct from the one-hot source. Thus the asymptotic amplitude transport has exactly the SAME Sierpiński influence support. Choose λ even to leave the entire parity board, including its named odd path, unchanged.

In particular at depth 2^s an interior named odd source is asymptotically silent under a large even perturbation of its raw magnitude; a marked extreme has slope one. This is a precise version of the past depth-127 full response span versus single-board extreme-source obstruction. An odd-path charge certificate cannot generally replace the raw amplitude sheet, since ancestry and influence are structurally different even at fixed parity.

## Connections and scope

The 27 and 127 occurrences, overlapping Sierpiński triangles, 1/8 wedge first-hit boundary, and the historical abstract tournament perspective register now have an exact path/word dictionary. It also recasts the peer's five-card local-deck warning and our all-order parameter-jet convolution: one chosen output ancestry can be named unambiguously while its source does not carry the relevant perturbation. Prime adjacency and absolute magnitudes must supply additional information; neither the fair parity model nor a deliberately perturbed row proves or disproves Gilbreath.

This closes ordered session 119 after starting at 120 and traversing all indices modulo 223 exactly once.
