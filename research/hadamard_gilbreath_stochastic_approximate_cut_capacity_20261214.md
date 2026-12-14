# A polynomial lower bound even for mixtures of Gilbreath forecast states

Keep the [fair-parity cap-two model and dyadic past/future cut](https://github.com/eliottcassidy2000/math/commit/6e24b7890ecc16780e9ba74c22de0a10573f78d4). Fix q=P(2|even) in (0,1) except 1/2. A stochastic D-state predictor assigns each history an arbitrary mixture of D common future laws. Suppose every assigned law is within epsilon total variation of its exact conditional future law. In the worst fixed cut,

    liminf (log_2 D)/(log_2(1/epsilon)) >= 1-h_2(q).

This complements the deterministic bound Theta(1/epsilon), which packing alone cannot transfer to mixtures. It permits time-dependent models, and needs no consistency between different cuts. It concerns the stated iid model, not prime gaps.

Pick a dyadic cut N and L<=N. Uniformly select one of the 2^L histories in the previous construction and call its old bits X. The event E that the first L future reads have no 1 has probability a=2^(-L), exactly independent of X. Given E, decode that future block as Y using inverse Pascal; then Y=X XOR B with iid Bernoulli(q) bits B. Thus I(X;Y | E)=L(1-h_2(q)).

The joint approximate law of X and future is within epsilon TV before conditioning. Conditioning on E costs at most 2epsilon/a in TV: compare the two subprobabilities on E with a common denominator a, then account for the change in event mass. Put delta=2epsilon/a. Under the approximate conditional law, X -> hidden-state index -> Y still holds, since E only depends on the future and decoder Y is a function of that future. Even though E can reweight X and the state, the information after conditioning is at most log_2 D by data processing.

The two conditional joint laws differ by at most delta. Couple them with mismatch probability delta. Applying the entropy bound |H(P)-H(Q)|<=h_2(delta)+delta log_2(K-1) to X, Y, and their joint alphabet gives an information difference at most 3h_2(delta)+4delta L. Therefore

    log_2 D >= L(1-h_2(q)-4delta)-3h_2(delta).

Choose L=floor(log_2(1/epsilon)-2log_2 log_2(1/epsilon)) as epsilon tends to zero and choose dyadic N>=L. Then delta tends to zero with L/log_2(1/epsilon) tending to one. The lower bound is a capacity statement for the open gate, debited by its true probability before conditioning, not an assumption that this gate is commonly observed. The upper bound O(1/epsilon) for fixed-cut codebooks remains available because deterministic forecast states are a special case.
