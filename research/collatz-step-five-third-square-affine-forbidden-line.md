# The step-five third-square sieve is a marked forbidden-line problem

The [through-32 audit](collatz-step-five-third-square-excluded-through-32.md) retains two equations on the same q,w,v. At the first live landing let y=(81q²+85)/113, n=(32q²−85)/113, rival z=w², and require v²=n+z. If the reverse word has denominator 3^s and numerator 81·2^L q²+c over 113, elimination gives the affine line
     
    113·3^s v² = (81·2^L + 32·3^s) q² + c − 85·3^s.
     
This is necessary, not by itself sufficient: the line must still carry the original w² read. For an odd prime ℓ not dividing 113·3^s, classify the simultaneous test using Q=q² as the **shared coordinate**:
     
    Q square,
    w² = [81·2^L Q + c]/(113·3^s) square,
    v² = [(81·2^L + 32·3^s)Q + c − 85·3^s]/(113·3^s) square.
     
This yields two reusable constant-veto cases before any Pell reduction. If ℓ divides 81·2^L+32·3^s, reject unless the constant (c−85·3^s)/(113·3^s) is a square mod ℓ. If w² or v² has a repeated root with Q=0 or with each other, evaluate the shared-root case separately; a Jacobi symbol of a product does not decide the three square constraints. More generally for a fixed (L,s), precompute on each ℓ^k a bitset indexed by c mod ℓ^k: mark c only if some one Q has all three square readings (and the preexisting chord-root marks at that modulus). This makes lookup independent of the number of reverse words having that clock. Division need not be performed at primes dividing 113·3^s: there the two integral linear equations give the definition of the same bitset, using tuples Q,w²,v².

There is an exact small-bank characterization of the first constant veto at a given pair (L,s): for any odd prime ℓ∤339 dividing 81·2^L+32·3^s, the forbidden offsets c are precisely 85·3^s+(113·3^s)N mod ℓ, where N runs over the (ℓ−1)/2 nonzero nonsquares. Thus precisely half of noncentral intercepts fail before any Pell step. This is about a pinned affine coefficient and not a uniform obstruction for all sufficiently long reverse words. If no such witness is available the original synchronized Pell orbit test is still needed.
