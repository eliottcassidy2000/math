# The late-carry prime prefix has an exact one-jump local law

2026-12-11. Euler's late-address argument for Erdős #50 compares the two sides of a large prime gap. One can compute the exact constants of the contribution from the *same locked prefix*, and the law applies beyond power gaps.

Use the independent prime model: each p is selected with probability 1/p and contributes f(p)=log(p/(p−1)); write X for the convergent random sum. Let A be a finite prescribed set of primes, a=sum_(p∈A)f(p), and B=product_(p∈A)(p−1). Along a sequence of scales P→∞ assume max A=o(P). It is allowed that A varies with P. For fixed 0<u<v<∞,

    Pr(A all selected, P(X−a)∈(u,v))
        ~ exp(−γ) log(v/u) / [B (log P)²].

For a fixed v>0, the corresponding probability with 0≤P(X−a)<v is asymptotic to exp(−γ)/[B log P]. These are locked-prefix probabilities, not a full law after summing over all possible competing prefixes.

## Remove all unmarked small primes

Choose a fixed c>0 with 1/c>v. For large P every unmarked prime p≤cP contributes more than v/P if selected. Hence for either event it must be absent. The exact probability of including the prefix and excluding all other primes through cP is

    (1/B) product_(p≤cP)(1−1/p) ~ exp(−γ)/(B log P).

Here the finite prefix factor is exact because replacing one exclusion by its inclusion multiplies that local probability by 1/(p−1). The remaining variables are untouched and independent. Put Y=P sum_(p>cP) ξ_p f(p). Its mean is O(1/log P) by summation over primes, so Y→0 in probability, proving the version including zero.

## Away from zero the tail is one jump

Fix a small ε>0. Split the remaining primes into cP<p≤P/ε and p>P/ε, calling the latter contributions small. The total selection probability in the first group is O_ε(1/log P), hence the probability of at least two selected primes there is O_ε((log P)^(-2)). For any fixed a₁,b₁ with 0<a₁<b₁<1/c, the expected number of its jumps of size in (a₁,b₁) is, when ε<a₁,

    sum_(p : a₁<P f(p)<b₁) 1/p
        ~ log(b₁/a₁) / log P.

This follows from the prime number theorem by partial summation on fixed multiples of P; f(p)=1/p+O(1/p²) only changes the endpoint by o(P). The small jumps have total expectation O(ε/log P), uniformly for fixed small ε. Their chance of exceeding any fixed η>0 is O(ε/(η log P)).

Bracket the desired probability by the one-jump windows (u+η,v−η) and (u−η,v+η) and the preceding two error events. With η fixed, let P→∞ and then ε→0; finally let η→0. This gives (log P) Pr(Y∈(u,v))→log(v/u). The same bracketing allows endpoints tending to u,v.

## What the two sides read

Suppose a point x is marked with a prefix a at scale P such that P(x−a)→1 and max A=o(P). For fixed κ>0, the locked-prefix mass in (x,x+κ/P) is asymptotic to exp(−γ)log(1+κ)/[B(log P)²]. For 0<κ<1 the locked-prefix mass in (x−κ/P,x) is asymptotic to exp(−γ)log(1/(1−κ))/[B(log P)²]; for κ>1 that left window contains a and switches to exp(−γ)/[B log P]. The boundary κ=1 reads a smaller offset, with its own exact law below.

In particular both upper slopes are infinite whenever P/[B(log P)²] is unbounded along such marked prefixes. Power separation is sufficient, not required. The estimate only quantifies the mass that uses the specified prefix, so it leaves the original tightly spaced address problem open.

## Critical aperture: the first subsequent selected prime

Let the left window about x have right endpoint x and left endpoint a+Δ, where Δ>0 and −log Δ/log P→β>1 (β=∞ is allowed). Continue to assume P(x−a)→1 and max A=o(P). The locked-prefix mass in that window is
     
    (exp(−γ)/(B log P)) [1−1/β+o(1)].

Indeed, after locking the prefix and excluding unmarked primes through cP as above, the conditional probability that no prime is selected up through 1/Δ is asymptotic to log P/log(1/Δ), by the ratio of Mertens products. Every selection below 1/Δ contributes at least Δ. Conditional on none, the independent tail beyond 1/Δ has mean O(Δ/log(1/Δ)), and Markov bounds the chance it nevertheless crosses Δ by o(1). Contributions above the upper window endpoint x−a are also o(1) by the previous first-moment bound. This gives the factor 1−1/β.

For example, if x−a=f(P)+o(P^(−2)), then the aperture of width exactly 1/P on the left has Δ∼1/(2P²). It retains **half** of the locked-prefix mass, rather than all of it or an extra factor 1/log P. For an offset at another polynomial scale the surviving fraction changes to 1−1/β.
