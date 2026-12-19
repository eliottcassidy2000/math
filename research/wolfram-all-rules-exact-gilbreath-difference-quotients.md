# Which Wolfram rules descend through the Gilbreath parity comparison?

The parity of an absolute difference is XOR. Thus iterating ordinary one-sided absolute differences and reducing modulo two gives D^m, with D=1+S and S the coordinate shift. On one spacetime parity class this is Rule 90 written in sheared coordinates: if u follows Rule 90 and z_t(i)=u_t(2i+t), then z_(t+1)(i)=z_t(i)+z_t(i+1) over F2. This is an exact comparison, not a prime distribution result.

**Census theorem.** Among all 256 elementary rules, exactly 32 define an autonomous rule on first differences. Starting at second differences, exactly the 16 affine rules do, at every depth. Rule 30 fails at *every* depth. Here autonomous means that for all two-sided binary inputs x,y with D^m x=D^m y, the outputs satisfy D^m F(x)=D^m F(y). The eventual behavior of a single public seed is a separate question, as in the [Rule 30 Prizes](https://www.rule30prize.org/).

**General theorem.** For a contiguous neighborhood of k bits, let d=min(m,k). Exactly 2^(d+2^(k−d)) Boolean truth tables descend through D^m. More explicitly, if V is the d-dimensional subspace of k-bit windows of sequences w with D^m w=0, the rule is precisely
```
f(z) = ℓ(z) + g(z+V),
```
where ℓ is a linear extension of a functional on V and g is arbitrary on the quotient. Fix one extension convention to avoid double counting.

## Proof

The kernel equation D^m w=0 is a two-sided recurrence of order m: the first and last coefficients of (1+S)^m are 1. Any m consecutive bits determine a unique kernel word; the k-window image has dimension min(m,k). Fix one such w. For an input x, the assumed descent implies F(x+w)+F(x) lies in the same kernel. If x is changed at finitely many sites, the resulting two output differences agree off a finite set. Their difference is a finitely supported kernel word, necessarily zero by the same recurrence. Since the k-bit input neighborhood can be changed arbitrarily by a finite edit, for each local w-window v the derivative f(z+v)+f(z) is constant in z. These constants are linear in v. Subtract a fixed linear extension to get an invariant function g. Conversely F(x+w)+F(x) for such an f is just a finite linear combination of shifts of w, hence in the kernel. Counting the possible functional and quotient table gives the formula.

For Rule 30, f(L,C,R)=L+C+R+CR over F2. Complementing the input gives f(1+L,1+C,1+R)+f(L,C,R)=1+C+R. In the full configuration this yields D^m(F(x+1)+F(x))=D^(m+1)x for m≥1. A single finitely supported spike makes that expression nonzero. The obstruction is an exact mixed parity register, not numerical evidence about the single-seed center column. A Gilbreath proof cannot only evolve this universal quotient and expect Rule 30 to close on it.

## Replay and lists

Checking the local derivative condition on every elementary truth table at depths 1,2,3,4 gives counts 32,16,16,16. At depths ≥2 the rules are 0,15,51,60,85,90,102,105,150,153,165,170,195,204,240,255. The extra first-difference-only rules are 23,24,36,43,66,77,113,126,129,142,178,189,212,219,231,232. The result identifies which local parity comparisons can transfer with no lost register, not which of the remaining single-seed traces are periodic or balanced.
