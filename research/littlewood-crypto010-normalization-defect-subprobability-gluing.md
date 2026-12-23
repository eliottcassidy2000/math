# 010: Sharp normalization defect for finite subprobability diagrams

Scope: [000010-single-framework](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000010-single-framework) is a security/modeling directory; metadata only. In the opening README of 222 it is listed among notes using finite rational weights with possible stopping mass. Our independent problem is the exact gap between gluing subprobability laws and gluing their separately normalized versions. No game or cryptographic reduction was read or developed.

Let mu be a probability law on finite intermediate states i. A second substochastic kernel has positive row masses s_i in [a,b], 0<a<=b<=1, and normalized rows P_i. If one conditions on the survival of the entire two-step process, the final law is
nu=sum_i mu_i s_i/(E_mu s) P_i.
If one instead separately normalizes the second row before composition, the law is
nu_0=sum_i mu_i P_i.
Total variation contracts under a stochastic kernel, giving
TV(nu,nu_0) <= (1/(2m)) E_mu |s-m|, m=E_mu s.

The sharp universal bound is
TV(nu,nu_0) <= (sqrt(b)-sqrt(a))/(sqrt(b)+sqrt(a)).
Proof: the function |s-m| is convex on [a,b], so it lies below its endpoint chord. Therefore E|s-m| <= 2(b-m)(m-a)/(b-a). Divide by 2m; the resulting (b-m)(m-a)/(m(b-a)) is maximized at m=sqrt(ab), by differentiating or applying AM-GM to m+ab/m. Substitution gives the stated formula. Equality occurs for two intermediate states with s=a,b, mu(b)=(sqrt(ab)-a)/(b-a)=sqrt(a)/(sqrt(a)+sqrt(b)), and disjoint deterministic output rows. This is sharp over real laws and can be approximated with rational ones.

For a fixed mu, normalization commutes for every choice of normalized output rows iff s is constant on the support of mu, by taking output to preserve the state label. For a particular kernel the defect may be hidden if distinct weighted states have the same normalized output rows. This is the precise joint-versus-marginal distinction.

## Several stages without intermediate normalization

For a finite path distribution made from normalized stochastic rows, the path survival weight of the original substochastic sequence is the product of its row masses. If stage j has range [a_j,b_j], the product lies in [A,B] with A=prod a_j, B=prod b_j. Conditioning the full path on survival rather than normalizing row-by-row therefore has
TV <= (sqrt(B/A)-1)/(sqrt(B/A)+1) = tanh((sum_j ln(b_j/a_j))/4).
The same bound holds after forgetting intermediate states. It is sharp as a worst-case path inequality: retain one persistent binary mark that chooses the low endpoint at every stage or the high endpoint at every stage, with the appropriate initial mixture, and keep the outputs distinct. Thus a small local defect has an exact additive log tariff rather than an arbitrary sum of total variations.

For equal endpoint ratio b/a=4, one stage costs at most 1/3. Two stages can cost 3/5, three 7/9, etc; a sequence of identical local odds ratios produces this rational boundary family. These are the exact normalization-discrepancy thresholds, not a claimed relation to Collatz trajectories.

Three archive roots: [marked-cell masses dyadic deletion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md), [exponentially invisible cycle seam logdet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exponentially-invisible-cycle-seam-log-determinant-moving-primes.md), [rational common-frame interpolation](https://github.com/eliottcassidy2000/math/commit/b40da265b2e714c91daa8ae4565c5a17c48af30e). The source catalog's distinction between named laws and stopping mass is the only connection asserted. This is a sharp probability diagram theorem, not a statement about a signature framework or quantum protocol.
