# A full prime-factor wheel on the balanced Mersenne fiber

The [balanced two-block collision bound](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md) gives chi-squared discrepancy O(1/L) from uniform modulo q=2^L−1, though individual residues can have polynomial relative bias. It yields a simultaneous roughness test at **every prime dividing this one repunit**, even when q is power-sized in the upper block. This is a special-family complement to the [two-radix fixed-power rough-pair sieve](https://github.com/eliottcassidy2000/math/blob/e015ea79f9a2edee80d6b65d3751c5d54bad8665/research/hardy-littlewood-digit-histogram-two-radix-rough-pair-sieve.md), not a sieve through all small primes.

Take exactly L ones in a binary word of length 2L and optionally fix an odd carry suffix below it. Let S be any subset of the prime factors of q. For the twin wheel A requiring that neither n nor n+2 be divisible by p∈S, write V=product over p∈S of (1−2/p). Then, uniformly in S and the suffix,

    Pr(A) = V (1+O(log(L+2)/sqrt(L))).

More generally, take two disjoint collections U,T of prime factors p≥5 of q. At a p∈U or T choose any nonnegative truncated valuation mark F_p(n)=log p sum_(1≤a≤e_p) 1_(p^a|n+c), with e_p≤v_p(q) and c=1 for U or c=3 for T. Write F_U and F_T for the respective sums. Then uniformly over the choices,

    E_balanced[1_A F_U F_T] = V H_U H_T + O(log²(L+2)/sqrt(L)),
    H_U = sum_(p∈U) (log p)/(1−2/p)^1_(p∈S) sum_(a=1)^e_p p^(−a),

and analogously for H_T. The error here is absolute; it need not be small relative to a rare pair of marks.

## Proof

A fixed suffix is invertible affine modulo q, so the balanced law retains chi-squared discrepancy O(1/L). For any square-integrable test f, Cauchy–Schwarz gives an expectation error at most O(L^(−1/2)) times its uniform L² norm. For f=1_A this norm is sqrt(V). To lower-bound V, use the usual Mertens product up to L², and beyond L² use sum_(p|q) log p≤log q=O(L) to see that the tail reciprocal sum is O(1/L). Thus V≫1/log²(L+2), giving the displayed relative error.

Under the uniform law the CRT coordinates by prime power are independent. Each admissible mark at p≥5 forces n≡−1 or −3 and avoids the forbidden residues 0,−2. This yields the exact model V H_U H_T. For the error bound, at uniform residue the rth moment of an individual F_p is bounded by C_r (log p)^r/p for 1≤r≤4, from the geometric valuation tail. For each such r,

    sum_(p|q) (log p)^r/p = O_r(log^r(L+2)).

To see this, partial summation of the prime Chebyshev bound up to L² gives the claimed order. Above L², bound (log p)^(r−1)/p by its value at L² (apart from an absolute small-L constant), and multiply by sum_(p|q) log p. Independence of distinct p now gives E_uniform F_U^4 and E_uniform F_T^4 both O(log^4(L+2)), by the multinomial expansion grouped by coinciding primes. The uniform L² norm of 1_A F_U F_T is consequently O(log²(L+2)), proving the error estimate. The same argument allows the CRT model sum over only some ordered distinct pairs, since its nonnegative integrand is still bounded by the corresponding product of total marks.

The use of collisions matters: total variation alone bounds a bounded test but does not give this relative survival error or the stated bound for growing logarithmic weights. The [Gilbreath 32-histogram selector](https://github.com/eliottcassidy2000/math/blob/1e1e8d59ff8fde3c7fe4812b8dcf6268a136062a/research/gilbreath-hardy-compact-21-chunk-square-cube-selector.md) is an exact counterpart on a specially designed family. Here the entire balanced fiber is retained. Neither construction identifies surviving rough integers as primes.
