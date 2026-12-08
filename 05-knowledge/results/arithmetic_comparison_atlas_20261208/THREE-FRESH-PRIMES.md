# Escaping the one-place forest: three fresh primes always suffice

The [one-prime forest](REPUNIT-FOREST.md) cannot move between reduced denominators. A different construction can do it from **every** rational centre without changing any of its old prime readings.

Fix \(x=a/c\in(0,1)\) in lowest terms, put \(b=c-a\), and take any positive multiple \(t\) of \(abc\). Write \(Q=1+at\), \(P=1+ct\), and set
\[
 y=\frac{aP}{cQ},\qquad 1-y=\frac{b}{cQ}.
\]
The identity \(cQ-aP=b\) makes the closing reading exact; no error estimate is needed. Both \(P,Q\) are coprime to \(abc\), and \(\gcd(P,Q)\mid b\), so they are also coprime to one another. The denominator \(cQ\) is reduced, \(y>x\) and \(y\to1\). We have \(y/x=P/Q\) and \((1-y)/(1-x)=1/Q\), so the set of changed places is **exactly** the support of \(PQ\). A prime on \(P\) is a new \(0\)-branch contact; a prime on \(Q\) is a new \(\infty\)-branch contact. All the old branches and depths stay put.

The two affine linear forms \(1+a(abc)n,1+c(abc)n\) are admissible: \(n=0\) gives two units modulo every prime. The admissible-pair form of Chen's sieve gives infinitely many positive \(n\) for which their product has at most three prime factors counted with multiplicity; see the introduction to [Maynard, 3-tuples have at most 7 prime factors infinitely often](https://ora.ox.ac.uk/objects/uuid%3Abf5a9e5e-9051-40cb-b52d-21b1fb49159f/files/m0c936f0fdc8767cb955d757941b94c74). Thus every rational \(x\in(0,1)\) has infinitely many moves \(y\to1\) that change **at most three fresh primes**. One can avoid any fixed finite prime set by including it in the modulus for \(t\). Reflection yields the corresponding moves toward zero.

Under Dickson's conjecture for these two forms, both are prime infinitely often, giving exactly two fresh primes. The template is tied to a real prime-pair problem, not an analogy: at \(x=1/2\) it uses \(P=2Q-1\) with \(Q\) odd. This does not show that two-place moves of *every other* template require such a conjecture, or establish an abc height bound. It identifies one concrete progression from one place (a rigid repunit forest), to two places (a prime-pair selector in this template), to three (unconditional exact return by a sieve).
