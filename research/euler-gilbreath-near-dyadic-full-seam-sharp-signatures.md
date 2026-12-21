# The Q near-dyadic seam signatures are all distinct

The [deficit bound](./euler-gilbreath-near-dyadic-deficit-envelope-signature-bound.md) gives at most Q signatures when the full seam h=c is available and Q is the least power of two at least c. This is attained for every c: the Q successive window phases are all nonzero and pairwise distinct.

Let a=Q−c and work on a cyclic Q-register. Its Lucas motif has generating polynomial f(z)=(1+z)^a over F₂. The near-dyadic layout repeats this motif in every Q-block, since j=M−c=(M−Q)+a and the bits of M−Q fill the high address. Even at the leading physical edge, a c-window cannot see the preceding motif: its last one would be c positions before the first one of the current motif. Thus the first Q physical indices already yield all cyclic window phases.

Suppose two cyclic length-c windows agree with phase separation d∈{1,…,Q−1}. Then g(z)=(1+z^d)f(z) mod (z^Q−1) has c consecutive zero coefficients. Rotate these zeros to the end. The resulting polynomial has degree at most Q−c−1=a−1. But z^Q−1=(1+z)^Q and g is divisible by (1+z)^a; the same holds after rotation. This forces g=0 in the cyclic register. That is impossible: 1+z^d has root multiplicity 2^v₂(d)≤Q/2 at z=1, while a<Q/2. The case Q=1 is immediate. Applying the same degree argument to f itself proves there are no zero windows.

This is exact signature distinctness at the full seam, not a complexity lower bound for every decoder.
