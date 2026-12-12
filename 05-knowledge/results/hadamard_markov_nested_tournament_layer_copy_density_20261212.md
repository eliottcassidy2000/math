# One-word Markov self-embedding has an exact two-clock density

Extend the iid nested-layer result to a finite-state Markov word X with strictly positive transition matrix P. A requested type a may land in a target of type in U(a), where the compatibility relation is reflexive. The source and target are the SAME word. As before a first omitted layer is required, and an embedding is an increasing list of compatible indices. For genuine tournaments, use ordinal sums of strongly connected layers of sizes in [m,2m), with induced embeddability as compatibility.

For a P-chain Y started at z define
\[
\tau_a=\min\{t\ge1:Y_t\in U(a)\},\quad K_a(z,w)=\Pr_z(Y_{\tau_a}=w),\quad h_a(z)=\mathbb E_z \tau_a .
\]
These are finite linear systems: with B the complement of U(a), the row-to-U entrance kernel is P_{*,U}+P_{*,B}(I-P_{B,B})^{-1}P_{B,U}; the mean is 1+P_{*,B}(I-P_{B,B})^{-1}1.

On pairs (a,z) define
\[
Q((a,z),(a',z'))=P(a,a')K_a(z,z').
\]
Let eta be the stationary law of Q. Then almost surely the maximal proper image density, attained by greedy search after any fixed first omission, is
\[
d_* = \left[\sum_{a,z}\eta(a,z)h_a(z)\right]^{-1}.
\]
Remarkably, the formula is what two independent clocks would give, even though both heads actually read the same word.

## Proof

Fix the first omitted index k. Let J_i be the greedy landing times, G_i=J_i-J_{i-1}, and F_t the natural filtration. Each J_i is a stopping time. After the skip, J_i>=i+1; the next request X_i is already known at F_{J_{i-1}} for every i>k. Conditional on this history the increment is a positive first passage from the last landing state. All these gaps have bounded second moments, uniformly by strict positivity of P.

If every U(a) is the whole alphabet, all greedy gaps after the skip are one and the answer is immediate. Otherwise choose a type a with a forbidden target. On a request of type a, conditional probability of G_i>=2 is at least min P. Bounded martingale differences for the indicators of G_i>=2 and the positive empirical frequency of a imply J_i-i grows at least linearly, almost surely.

For any fixed L>=1, eventually J_{i-L}>=i. On this event, measurable at F_{J_{i-L}}, the entire block of the next L requests X_{i-L+1},...,X_i is already known before the fast clock processes it. Thus the conditional mean of G_i given F_{J_{i-L}} is
\[
\delta_{X_{J_{i-L}}}K_{X_{i-L+1}}\cdots K_{X_{i-1}}h_{X_i}.
\]
The mean difference G_i - E[G_i | F_{J_{i-L}}] averages to zero almost surely: split the indices into the L residue classes modulo L, and use the square-integrable martingale strong law on each (uniform unconditional second moments suffice). The finitely many exceptional early indices do not affect the limit.

Every K_a has common minorization of mass at least epsilon=min P: a fixed admissible target has probability at least epsilon from every starting state, just by being the first step. In the displayed formula we can therefore replace the initial point mass by a fixed arbitrary law, with uniform error at most 2(max h)(1-epsilon)^(L-1). The resulting finite-block function of the request word averages to its stationary Markov expectation by the ergodic theorem. Now let L tend to infinity. The same minorization identifies the limiting stationary mean with the reward under Q: start the request clock stationarily and compare the fixed initial landing-state law with a Q-stationary start conditionally on each fixed request block. Q has a unique stationary law since its two-step kernel is positive: take the intermediate demand to be z', so that the second fast move can land at z' by reflexivity, and use positivity of P for the slow transitions. This proves J_i/i tends to the stated inverse density.

As in the iid proof, greed minimizes all landing indices among maps with the same first omission. Countably many initial omissions cause no exceptional null-set issue. Bounded layer sizes and the same ergodic mean size along both heads prove the genuine physical-vertex density statement as well.

## Two nested types, fixed stationary law

Take a<b, and set P(a,b)=u and P(b,a)=v. Put lambda=1-u-v, pi_b=u/(u+v), pi_a=v/(u+v). Requests for a cost one; after a b request the fast head lands at b. If the next b follows r copies of a, its expected excess gap is (P^(r+1))_{ba}/u = pi_a(1-lambda^(r+1))/u. At a stationary b request the immediately preceding run has length zero with probability 1-v, and length r>=1 with probability vu(1-u)^(r-1). Hence
\[
d_*^{-1}=1+\frac{\pi_a\pi_b}{u}\left[1-(1-v)\lambda-
 \frac{vu\lambda^2}{1-(1-u)\lambda}\right].
\]
For the same uniform type frequencies, symmetric switching at u=v=1/4, 1/2, 3/4 gives exact densities 5/8, 2/3, 3/4, respectively. Both types can be real strong tournaments: use the three-cycle and the four-vertex transitive spine with the extreme arc reversed. This is distinct from the incomparable-type calculation, where the required landing state is forced rather than propagated through K_a.
