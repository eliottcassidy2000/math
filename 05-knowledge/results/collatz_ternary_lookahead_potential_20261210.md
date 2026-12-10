# A local Collatz policy with ternary digit cost at most \(13/6\)

**Proved, with a finite integer certificate.** There is a policy for the [ternary unit readout controller](collatz_ternary_unit_horizon_20261210.md) that strips any \(n\) ternary digits of a unit in at most \(\lfloor(13n+81)/6\rfloor\) shortcut steps and leaves a unit. The policy needs at most twelve visible ternary digits at each decision. Consequently any unit modulo \(3^r\) is reachable by an actual shortcut orbit from **some** positive odd integer of exact 3-adic valuation \(r\) within
\[
             \left\lfloor\frac{13(r-1)+81}{6}\right\rfloor+2
\]
steps. It improves the long-block slope \(37/16\) to \(13/6\); the earlier exact blocks can be shorter at small depths. It neither assumes nor establishes this bound for the literal tournament seed bank, for which the order-specific deterministic barrier remains.

## 1. A partially observed inverse problem

Use the unit state \(y\bmod M\), \(M=3^{11}\). The next ternary digit extends it to \(v=y+bM\bmod3M\), \(b\in\{0,1,2\}\). A positive gap \(e\) with \(e\le12\) is allowed when \(2^e v\equiv1\bmod3\) and
\[
                    z=(2^e v-1)/3\bmod M
\]
is a unit. These are all finite exact choices; the exponent cap just limits this policy and is not a least-cost claim. Dividing by 3 loses exactly the digit we inspected. Thus at the next inverse move we again know an eleven-digit state and can inspect one new digit. For a target of too little supplied precision, lift it arbitrarily at the outset to precision \(3^{n+11}\), apply the policy, and finally project to the requested modulus. No lifted digit beyond that precision is read.

An integer potential \(\Phi\) is sufficient if for every \((y,b)\) one allowed branch satisfies
\[
                       6e+\Phi(z)\ \le\ 13+\Phi(y).
\]
The selected gap is now a local policy even if the unseen digits are adversarial. Sum over the chosen inverse steps; total cost is at most \((13n+\max\Phi-\min\Phi)/6\).

## 2. Generating and independently checking the potential

For an array \(V\) on the unit states, define the monotone map
\[
                FV(y)=\max_b\ \min_{\text{allowed }e}\{e+V(z)\}.
\]
The replay starts with the zero array, computes \(V_i=F^i0\), and constructs
\[
                 \Phi(y)=\min_{71\le i<83}\bigl(6V_i(y)-13(i-71)\bigr).
\]
This is how the potential was **found**: a twelve-phase iterate cycle suggests taking the lower envelope after subtracting the proposed drift. The proof need not infer an iterate cycle or its stability. The [exact integer replay](../../04-computation/experiments/collatz_ternary_lookahead_potential_20261210.js) verifies the displayed one-step inequality by listing legal branches at all \(354{,}294\) state/digit pairs, and obtains \(860\le\Phi\le941\). No floating point optimization or long-run extrapolation enters the check.

Apply the policy for \(n=r-1\) strips and use at most two final steps to reach the remaining unit modulo 3 from zero. As in the block controller, reverse the recorded inverse decisions and impose the resulting actual parity word by a CRT lift of \(x\equiv 3^r\bmod 3^{r+1}\). The leading step in the word is odd, so the positive CRT representative is odd. This argument controls inverse time, not the minimum starting height, and the lookahead digits do not operate on the forward physical tournament grammar.

## 3. What the certificate leaves open

The construction trades an enormous word enumeration for a small alphabet with a potential inequality. The projected state alone is insufficient: the extra digit is the precision lost by the inverse division. Reading a fresh digit **before** selecting a branch and taking the maximum over it gives a valid upper bound even for a target selected adversarially. The restriction to capped exponents and one-digit lookahead does not prove a matching lower bound; reducing the slope to 2 or separating it from 2 is open in this note.
