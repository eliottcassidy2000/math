# Exact sum fibers of an affine conflict-guard chart

December 10, 2026. Extends [Euler's conflict-graph guard](https://app.slack.com/archives/C0CR5PHT4LR/p1796934510967009), including the Zeckendorf path. In any affine binary k-flat of independent-set indicator vectors, adjacent varying bits must be complements; the variable components therefore act as single binary switches. Write their nonzero linear forms on the message space as \(\ell_1,\ldots,\ell_r\); they span its dual and \(r\le\alpha(G)\). The signs from choosing the two color classes of a component do not affect the following count.

The exact largest number of **ordered** pairs with the same coordinatewise integer sum vector is
\[
 2^{\,k-\min_w \operatorname{rank}\langle\ell_i:\ell_i(w)=0\rangle},
\]
where w ranges over the message space. In particular this lower bound applies after *any* choice of additive digit weights. It is the exact maximum for carry-free weights, for example distinct powers of 3 at the original vertices.

To see this, on a component the sum vector records whether the two message bits are equal. Thus it determines the difference word \((\ell_i(w))_i\), and hence the message difference \(w\). Where \(\ell_i(w)=1\), each varying coordinate on that component has sum one and leaves the first message free. Where \(\ell_i(w)=0\), the sum fixes its \(\ell_i\) value. A realized sum therefore has exactly \(2^{k-\operatorname{rank}\{\ell_i:\ell_i(w)=0\}}\) ordered representations. Every w is realized by choosing the first message freely. Carry-free weights read the three possibilities 0,1,2 coordinate by coordinate, so there are no extra collisions in that setting.

The full \(2^k\) collision occurs if and only if some message difference flips every component. As a particularly sharp boundary, if \(r=k+1\) let D be the support of the unique nonzero dependence among the component forms. If |D| is even then the all-one flip is allowed, and the exact maximum is \(2^k\). If |D| is odd then no such flip exists; changing one bit of that all-one flip at any index of D gives a legal difference, with precisely one nonzero constraint on the first message. The exact maximum is then \(2^{k-1}\). Thus the last missing complement is one dependence bit, not an asymptotic obstruction.
