# Which commensurable prefix pairs force recovery in the pooled carry test?

The [signed two-prefix theorem](https://github.com/eliottcassidy2000/math/blob/82d1d2c4d2312f1200ed395e01791baf576b8a68/research/hardy-littlewood-logarithmic-windows-single-signed-carry-pool.md) uses the early addresses αt and α²t in logarithmic time t. For arbitrary commensurable addresses α^a t and α^b t, with a,b distinct positive integers, the corresponding abstract recovery test is sharp: **it forces convergence if the reduced pair (a/g,b/g), g=gcd(a,b), contains an even integer**. If both reduced integers are odd it admits an explicit nonconvergent monotone cumulative model. As before the positive weights on the two addresses can be unequal; they must sum to one.

The window size, all-depth carry compression, and either two incommensurable signed integration lengths or all fixed signed lengths are as in the linked result. They give the same local limit equations below; only the choice of addresses changes. No forecast on the actual primes is proved here.

**Proof of recovery.** Denote the lower and upper limits of the normalized count by m and M. Exactly as in the signed-pool argument, boundedness and the positive weighted product equation imply 0<m≤M and mM=1. For clarity, select an extremizing sequence T_i→∞ and extract simultaneous compact limits f_j(s) of the normalized count at α^j(T_i+s) for the finitely many j used below. With θ∈(0,1), the equations on the common s-coordinate are

    (θ f_(j+a)+(1−θ) f_(j+b)) (α^(−j) f_j' + f_j)=1.

All profiles lie in [m,M]. The product equation gives f_j'+α^j f_j between α^j/M and α^j/m. If f_0(0)=M, integration from any s≤0 to 0 forces f_0(s)=M on the entire negative half-line. Its equation then makes both next profiles identically m there, since a positive average of numbers at least m can equal m only if both equal m. Likewise an identically minimal profile forces both successors to be identically maximal there: its derivative is zero and mM=1. Thus the profiles alternate between m and M along every address path.

The node at index ab/g can be reached via b/g successive a-steps or a/g successive b-steps. Since a/g,b/g are coprime and one is even, those path lengths have opposite parity and demand different values unless m=M. Therefore m=M=1. The converse follows from the original signed-pool argument. The same proof applies to more than two positive weights whenever one index admits two representations by the moves with opposite total-length parity.

**Failure when both reduced integers are odd.** Fix η≠0 and use the normalized profile
     
    f(t)=exp(η sin(π log(t)/(g log α))).

Then f(α^a t)=f(α^b t)=1/f(t). It fails to converge, while its derivative is O(1/t), so the cumulative model A(x)=V(x)f(log x) is eventually increasing. For H=o(x), its normalized late-window read is f(log x)+o(1), hence both-address signed pools pass. If H=(log x)^C with C>k one can take the integer part of A, because its endpoint rounding errors are negligible on that window's expected scale. This is an abstract model, not a prime counterexample.

For example, α² and α⁶ do not give two independent recovery constraints: after division by their common address step the moves are 1 and 3, both odd. By contrast α² and α³ recover convergence, with a common node after three steps of size two or two steps of size three. The obstruction is the parity of address paths, not merely the number of distinct early prefixes.
