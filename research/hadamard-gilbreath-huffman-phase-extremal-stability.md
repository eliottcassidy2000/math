# Phase stability of the worst Huffman rounding surcharge

Use the [periodic Kraft dual](https://github.com/eliottcassidy2000/math/blob/f2a657a0af68b0a678cca7c116df0e553849d6cf/research/erdos-1440-huffman-phase-limit-general-functional.md):
`R(mu)=max_{0<=u<=1} [u-2^u + E g({Theta+u})]`, where `g(v)=2^v-v`, periodically extended, and Theta has law mu.

Let u*=log_2(1/ln 2), theta*=1-u*, c=3-2sqrt(2), and K=1+u*-1/ln 2=0.08607133.... Then **R(mu)<=K, with equality only when Theta=theta* almost surely**. More quantitatively, if R(mu)>=K-epsilon, for some phase a we have
`dist(a,theta*) <= sqrt(2epsilon)/ln 2`
and
`E dist_circle(Theta,a) <= epsilon/c`.
Thus near-worst redundancy forces the entire phase distribution to concentrate, not merely to have a large Fourier mode. The same bounds hold for finite label probabilities after adding the largest label mass to epsilon, by the known finite dual gap.

Proof. Set A(u)=u-2^u and choose a maximizing u for the dual. A has a unique maximum at u*, and its second derivative is <= -(ln 2)^2 on [0,1]. On the circle g attains its maximum 1 only at zero; convexity on the first and second halves gives `1-g(v) >= c min(v,1-v)` by the two chords through g(1/2)=sqrt(2)-1/2. The two nonnegative deficits add exactly to K-R(mu), so use a=-u modulo 1. For a simpler bound at the single fixed phase, `E dist_circle(Theta,theta*) <= epsilon/c + sqrt(2epsilon)/ln 2`. Conversely the periodic g is Lipschitz with constant 2 ln 2-1; choosing u=u* shows `K-R(mu) <= (2 ln 2-1) E dist_circle(Theta,theta*)`. This separates a source merely having a resonant subsequence from one approaching the largest possible surcharge.