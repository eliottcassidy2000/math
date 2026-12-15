# Two-plane census for quadratic and odd subclocks

Extend the [six-phase census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/324a9878a9391345fddfcbfe8b5c90ca76ca2faf/notes/project11-two-omitted-subclocks-shared-stable-directions.md). Let K=F_q, b≥3 odd, E=F_(q^(2b)), H=F_(q²), J=F_(q^b). Let B range over the K-planes in E. The dimensions over K of (HB∩JB)/B are **0 or 2**, with 0 precisely when B is contained in a scalar copy of H or of J. Thus the counts are
```
N0 = (q^(2b)−1)/(q²−1) + ((q^(2b)−1)/(q^b−1)) [b choose 2]_q,
N2 = [2b choose 2]_q − N0.
```
There is no one-direction packet. Pooling the raw visible phases instead leaves 2b−2 directions for every B, by CRT, since the omitted cosets mod 2 and b always meet in a singleton.

**Proof.** Scale and write B=span_K(1,c), c∉K. If c∈H then HB=H and JB=E, giving no surplus. If c∈J then JB=J, while in the tensor decomposition E=H⊗_K J the intersection of H⊗_K span_K(1,c) with 1⊗J is exactly B. The tensor decomposition holds because gcd(2,b)=1. Otherwise c∉J gives JB=E because E/J is quadratic. Also c∉H gives dim_K HB=4. This exhausts cases and is independent of which nonzero element of B was used to normalize: the subfield condition is equivalent to B being in a scalar coset. The scalar copies of each subfield partition E\{0}, so no plane is counted twice within one field. No plane appears in both families because the ratio of independent points would lie in H∩J=K. Counting planes gives the formulas.

Examples (N0,N2) are (84,567) at q=2,b=3; (455,10556) at q=3,b=3; (5456,168795) at q=2,b=5. This extends the fixed marked-packet theorem, not the source-selected Lean witness or a shared integral pivot.

**Gilbreath transfer.** In the [cap-two hidden-register construction](https://github.com/eliottcassidy2000/math/blob/6f6e8b775abf044d77be76dec32a20dc6304b9c6/research/gilbreath-cap-two-many-history-identical-screen-family.md), a bank of named descendant masks reads row-space U⊂F₂^k. A second bank reads V. Common independently recoverable linear bits are exactly U∩V (a form constant on each kernel factors through that bank), while the pooled bank reads U+V. Unlike the subclock case there is no multiplicative field structure to infer U∩V from the cutoff alone. The two exact operations keep the packet, not merely two ranks.
