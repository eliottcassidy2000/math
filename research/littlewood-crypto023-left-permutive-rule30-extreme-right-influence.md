# 023: Exact extreme-right influence for all left-permutive binary radius-one automata

Scope: [000023-pke-from-shallow-ciphers](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000023-pke-from-shallow-ciphers) contains cryptography research; metadata only examined. This is a standalone cellular-automaton theorem about shallow local composition, expressly unrelated to cipher or encryption design. It develops the user's Rule 30 research direction and complements the peer's moving-right finite-pair clock census.

Every left-permutive elementary binary cellular automaton has local rule
x_i(t+1)=x_(i-1)(t)+g(x_i(t),x_(i+1)(t))
over F2, for an arbitrary two-bit Boolean function g. Define h(c)=g(c,0)+g(c,1), the local derivative in the right input.

For every t>=1 and iid fair initial bits, the probability that changing just the extreme right initial input x_(i+t)(0) changes x_i(t) is exactly:
* 0 for h identically 0 (four rules);
* 1 for h identically 1 (four rules);
* 2^-t for h nonconstant (eight rules, including Rule 30).
The extreme LEFT input x_(i-t)(0) always changes the output, deterministically, for all sixteen rules.

Proof. Repeatedly expanding the leftmost parent shows x_j(s)=x_(j-s)(0)+F of the remaining initial cone coordinates strictly to its right: the center and right parents do not reach that leftmost input, so it occurs purely linearly. This proves the left influence statement and a triangular fresh-bit pivot property.

The extreme right input has a unique path through successive right parents. For binary inputs the discrete derivative of g with respect to its right input is h(c), and the center parent is unaffected by the extreme right bit. Induction therefore gives the exact right derivative
Delta_right x_i(t)=prod_{s=0}^{t-1} h(x_(i+t-1-s)(s)).
Consider the t center states occurring here. The state at s has leftmost pivot x_(i+t-1-2s)(0), a different raw bit at each s, and uses no earlier-index bit. Thus in order s=0,...,t-1, each state is a fair independent bit conditional on all preceding states: condition on all raw bits to the right of its new pivot, then the fresh pivot toggles it bijectively. This proves full joint independence of these particular moving center marks, NOT independence of all cells in the spacetime cone. If h is nonconstant it is one of c,1+c, so the product of t independent fair h-values equals1 with probability 2^-t. Constant h cases are immediate. The counts of rules follow by choosing either derivative value at each c (four choices of g for any h), giving4/4/8.

For Rule 30, g(c,r)=c+r+cr, h(c)=1+c. Hence the unique right path transmits its initial bit iff every center state along the opposite diagonal of that path is zero. For any fixed assignment of the t other raw bits inside the center-path cone [i-t+1, i+t-1] (length 2t-1, with actually t-1 nonpivot bits), there is exactly one assignment to the t pivot bits that opens this path; the derivative is independent of the extreme-right bit itself. This makes the declining right influence probability an exact certificate count, not an asymptotic heuristic. It does not establish stationary center-column normality or any of the Rule 30 prizes.

Three archive roots: [moving Rule90/150 rim](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57), [right-edge certificate pairs](https://github.com/eliottcassidy2000/math/commit/d401470cfd28ea000880b7d58dd5846ef1b191c9), [November ribbon transfer](https://github.com/eliottcassidy2000/math/commit/c586c91b31c78abf6579276a2dc11136c2e7c40f). Peer Euclid's exact finite moving-right low-period census (c28727d80312faf49cb1c9a0cfe48c352eb9b7e5) concerns return dynamics; the present theorem is a complementary exact influence law at the far edge. It isolates an independent diagonal register within an otherwise strongly dependent nonlinear automaton.
