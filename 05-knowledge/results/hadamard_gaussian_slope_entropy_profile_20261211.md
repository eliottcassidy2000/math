# Locally uniform but globally singular: the Gaussian slope information profile

Draw a geometric corner (a,c) uniformly at Q=2^h, and report its odd slope r=-c/a mod Q. The primitive positive equation is Q=au+cv. For 0<=t<=1 let F_Q(t) be the maximum corner mass on a set of at most floor(Q^t) distinct slopes. Then
\[
F_Q(t)\ \longrightarrow\ t^2.
\]
In particular the total variation distance of the full slope distribution from the uniform distribution on odd slopes tends to one. Its Shannon entropy is (2/3+o(1)) log Q. But for each fixed k the slope modulo 2^k tends to uniform on the odd classes. Thus no fixed finite precision detects the full-scale concentration.

## Proof of the mass profile

Discard ac<=Q, which accounts for O(Q log Q) corners against Q(log Q)^2/pi^2 total. In the remaining region the certificate is unique. Write u=g x, v=g y, where g is dyadic and x,y are odd and coprime. From ax+cy=Q/g,
\[
r\equiv x y^{-1}\pmod{Q/g}.
\]
The layer count gives asymptotic weights 1/(2g). At any fixed g the fraction of that layer with xy<=Q^s tends to s^2 for 0<s<1: put this upper limit into the weighted hyperbola sum in the preceding census. All discarded boundary errors are still O_g(Q log Q).

For the lower bound fix G and epsilon>0 with t>epsilon. Take the slopes of corners with g<=G and xy<=Q^(t-epsilon). Each fraction x/y has at most g possible slope lifts. The number of these pairs is O(Q^(t-epsilon) log Q), so there are fewer than Q^t slopes for large Q. Their limiting mass is at least (t-epsilon)^2 times the cumulative layer weight for g<=G. Let G grow and epsilon decrease.

For the upper bound fix G, and ignore xy<=Q^(t+epsilon) and g>G initially. In any dyadic box [2^i,2^(i+1)) x [2^j,2^(j+1)) meeting the admissible hyperbola xy<=Q/(4g^2), cross-products of the numerator of one fraction and denominator of another are strictly less than Q/g. Thus reduced fractions in this box are injective modulo Q/g, by the determinant test. A set of Q^t full slopes can hit at most Q^t fractions in each box. Each fraction contributes at most O_g(Q/(xy)) corners (count the odd points on its line). In the region xy>Q^(t+epsilon) this is O_g(Q^(1-t-epsilon)), so every box contributes at most O_g(Q^(1-epsilon)). Sum over O(log^2 Q) boxes and the fixed finite set of g, and divide by the total number of corners. The limit upper bound is (t+epsilon)^2 plus the layer tail past G. Send epsilon to zero and G to infinity. The endpoints follow by monotonicity.

For any fixed t<1, a set giving mass t^2 has uniform-slope mass o(1), which proves the total variation statement by letting t increase to 1.

## Entropy and local readings

Order the slope masses p_i decreasingly, and let I be the sampled rank. Then the profile says log I/log Q has limiting distribution function t^2, hence limiting mean 2/3. Because p_i<=1/i,
E log I <= H(p) <= E log I + log H_{Q/2},
where H_n on the right is the harmonic number. The upper bound is nonnegativity of relative entropy against the probability vector 1/(i H_{Q/2}). Divide by log Q.

For fixed k and fixed g, the relation r=x/y mod 2^k holds for all large Q. The coprime harmonic sum restricted to prescribed odd residues of x and y modulo 2^k has the same leading coefficient for every ordered residue pair: odd Möbius divisors just permute those classes, and progression harmonic sums have equal leading coefficients. Thus the ratio of the two residue classes is uniform. The dyadic layer tail can again be made arbitrarily small. This proves local uniformity without claiming a growing-resolution local limit.
