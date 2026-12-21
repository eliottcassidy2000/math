# Correction: horizontal stride cancellation is not right-edge inversion

The original version incorrectly identified the old right edge with the horizontal difference of the new right edge. **The unconditional skip-stride lower bound for right-edge appends, and the numerical reserves based on it, are withdrawn.** The horizontal identities remain valid, as does the right-edge Pascal parity relation.

An old single driver d=4 followed by entering gaps 2 and 1 produces y=(2,2) and z=(1,1,1). Thus d exceeds the endpoint sum of z. For a right-edge fold the actual relations are y_(i+1)=|y_i-d_i| and z_(i+1)=|z_i-y_i|, not y_i=|z_i-z_(i+1)|.

For a *horizontal* array D²z, the reverse triangle inequality still proves D²z_i<=|z_i-z_(i+2)|. The following cap-two statement is also horizontal.

## Exact cap-two dyadic comparison

On a final strip z with entries in {0,1,2}, the output of any single cone D^k z is odd exactly when its usual Pascal XOR parity is one. If that cone contains a 1 and the output is even, the output is **zero**. If the entire cone is even, divide by two and use ordinary XOR.

Proof of the additional claim: a height 2 can only arise from children 0 and 2. By induction the child of height 2 must have its whole source interval even. The only input outside that interval is one endpoint of the parent cone. If it were odd, its coefficient 1 in Pascal parity would make the parent odd, contradiction. Thus a height 2 certifies that the entire cone was even. This proves the classification, including the base at depth zero.

Consequently for k=2^r and cap two, only the two endpoint parities and the Boolean presence of a 1 in the whole interval matter, and
```
D^k z_i <= |z_i-z_(i+k)| <= z_i+z_(i+k).
```
The integer mass observer now splits into **k independent stride-k paths**. The cap matters: the strip (3,1,0,0,3) gives height 2 after four differences despite identical endpoints. Thus the binary Frobenius law cannot be lifted by replacing XOR with absolute difference on a general cap-three tape.

