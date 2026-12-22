# Exact odd-radix classification for the two-step reflected power

Let b≥5 be odd, put B=b², M=B+1 and V=v₂(B−1). In the binary-digit set in base b, powers of M create a new fiber iff b−1 or b+1 is a power of two. At b=5,7 the greatest extra dyadic depth beyond M is V. At all other admissible b it is V−1. Since v₂(M)=1, the first power at which the fibers stabilize is respectively M^(V+1), M^V, or M itself in the no-anomaly case. This closes the first even stride of [Hadamard's reflected power criterion](https://github.com/eliottcassidy2000/math/commit/0e47ef318b3cec4d7aa8dd8a8ea070237692c249).

Proof. Let A and C be the odd parts of b−1 and b+1, respectively. They are relatively prime. Write the sum of the two signed half-words as s=c₀+b c₁, with c_i in {−2,−1,0,1,2}. Every such coefficient pair can be split into the two half-words. Divisibility of s by L=AC is equivalent to
    A | c₀+c₁,   C | c₀−c₁,
because b is +1 modulo A and −1 modulo C. The two tested quantities both lie in [−4,4] and have equal parity.

If both A,C>1, then both are ≥5 except possibly one equal to 3. If both are ≥5 the two tested quantities vanish. If one is 3 and the other at least 5, the latter forces one quantity zero, hence the former is even; its only possible even multiple of 3 in the interval is zero. Thus s=0, so by the half-word criterion no extra dyadic depth appears.

If A=1 and C≥5, necessarily c₀=c₁, so every nonzero s=c₁(b+1) has at least one factor of 2. Here b−1 is a power of two and b≥5, so v₂(b+1)=1. Taking c₁=1 attains v₂(s)=1. Dually, C=1 and A≥5 force c₀=−c₁ and the choice c₁=1 gives v₂(s)=v₂(b−1)=1. The half-word numerator agrees with s modulo 2^V, so the largest possible extra depth is V−1. The only exceptional cases with one odd part 1 and the other 3 are b=5,7. The choices (c₀,c₁)=(−2,1) and (2,1) give odd s=3 and 9 respectively and attain the full V. This is exact for arbitrary b at stride two, not a claim about longer even strides.

Archive: [Pisano ramification shells](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b), [negacyclic Gaussian ranks](https://github.com/eliottcassidy2000/math/commit/71741fefa6680cd6665e3cbbfadc52237cbbbc34), and [signed anchor collisions](https://github.com/eliottcassidy2000/math/commit/696cbba6df68889178314ce986ba7f3a845c46b0). No implication for decimal pi or the Fermat-prime cutoff.
