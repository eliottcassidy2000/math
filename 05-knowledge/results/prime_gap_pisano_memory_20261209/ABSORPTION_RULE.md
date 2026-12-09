# General absorption rule for a p²qr wheel

For distinct primes p,q,r let W=pqr, and let K=lcm(pi(q),pi(r)). Removing the redundant p factor of p²qr from the coprimality sieve does not change a single live site. The Fibonacci upgrade is different. Always pi(p²)/pi(p)=p^epsilon with epsilon in {0,1}, since a matrix of the form I+pA has p-th power I mod p². Consequently
\[
 \frac{\pi(p^2qr)}{\pi(pqr)}=
 \begin{cases}
 p,&\epsilon=1\text{ and }v_p(K)\le v_p(\pi(p)),\\
 1,&\text{otherwise}.
 \end{cases}
\]
The corresponding joint period lcm(m,pi(m)) can only increase by a factor p, and does exactly when at least one of the newly increased valuations (the arithmetic-address exponent or the actual clock exponent) exceeds the former maximum. Matching the unweighted candidate word is therefore weaker than matching the phase even when the same period survives.

For p>5 the golden polynomial X²−X−1 gives a clean split. If 5 is a square mod p both eigenvalues are in F_p and their orders divide p−1. If not, they are exchanged by Frobenius and their product is −1, so M^(p+1)=−I and the order divides 2(p+1) but not p+1. In either case v_p(pi(p))=0. Thus for p>5 the lift is visible on the composite wheel precisely when the local square actually lifts and neither other prime already supplies a factor p in its clock. There is no assumption that the local lift always occurs. This explains why the examples 11→10 and 19→18 are examples of split primes attaining the bound, not the universal prime rule.

One can read the square-7 example as exact integer transport: two exponents differing by 240 are indistinguishable on the baseline mod-210 Fibonacci state, but are distinguished by (M^240−I)/7 mod7 on the square lift. Iterating this difference gives a line of seven states. This is the same prime digit that the two physical tournament readers recover from their first normalized output digits; there is no independent extra choice to spend twice.
