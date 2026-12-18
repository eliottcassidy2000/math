# Which single Collatz reversals can a chord cap actually supply?

The [two-rail matching compiler](./gauss-outer-chord-collatz-two-rail-matching-and-hamilton-compiler.md) gives Hamilton count 1+2^(g−1) for one selected reversal of length g=x−y. As the integer radius is allowed to vary, a positive gap g occurs **exactly** when g is even and, for at least one h≥3 and s∈{−1,1},

    y=(3g+s)/(2^h−3) is a positive odd integer with y≥3.

Indeed x=y+g gives the exact signed odd Collatz relation 2^h y=3x+s; since y is odd this is the exact halving valuation. The integer radius must satisfy sqrt(x²+y²)≤R≤x+y−1. Such an integer exists precisely when (x−1)(y−1)≥1, equivalently y≥3 here. One may take the outermost allowed integer R=x+y−1. This proves sufficiency without a separate modular-circle assumption.

For each h the admissible g occupy two classes among the even integers, of combined relative density 2/(2^h−3), with at most two excluded small terms. This follows from invertibility of 3 modulo 2^h−3. For h=3 these are g=2 or 8 mod 10, apart from the small y=1 exception. The union over all h has a natural density relative to the positive even integers. Indeed each finite union is periodic apart from finitely many exclusions, while the tail h≥H contributes O(X·2^(−H)+log X) to even g≤X: h is O(log X) by the size of 3g±1, and count each residue class in the interval. Thus the finite periodic densities converge to the actual union density. It lies between 2/5 and

    Σ_(h≥3) 2/(2^h−3) ≤ 2/5+4/13 = 46/65.

So even after allowing all radii and both rails, a positive fraction of even gap lengths still cannot be supplied by one marked reversal. This is a restriction on that particular compiler, not an exclusion of the associated odd values from Chan–Pak: other tournaments, or several marked arcs, can give them. It separates the integer chord-height test, the 2-adic exact-step test, and the exponential Hamilton-path weight rather than counting them as interchangeable.
