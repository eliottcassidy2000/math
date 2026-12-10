# An exact local–global sign defect for integral planar crossing orbits

December 10, 2026. Extend the [p-adic crossing orbit classification](https://github.com/eliottcassidy2000/math/commit/188aa4656c9101c58cf899171bcc175cc3693a70) across all primes at once. This asks for a formal map with coefficients in Z, not for a separate map in each completion.

For g=x+O(x²) in Z[[x]], define the prime-power register

    I_p(g) = ( [x^(p^v−1)]g mod p : p^v≥3 ).

Consider the ordered axes and the graph y=g(x). Two such integral crossings for g,h are formally determinant-one equivalent over Z exactly when there is a **single common sign** ε∈{1,−1} with I_p(g)=ε I_p(h) for every prime p. An equivalence preserving the graph parameter x exists exactly when the registers are equal. Allowing the axes to swap does not add an integral equivalence, since the tangent-normalized diagonal would then require an integer unit λ satisfying λ²=−1.

In particular let

    g=x+x²+x⁴,     h=x+x²−x⁴.

They are equivalent over each Z_p and consequently over the profinite coefficient ring, but not over Z. At p=3 their only nonzero register requires the positive sign; at p=5 it requires the negative sign. All other registers vanish. This is an exact local–global defect for formal branch comparison, not a failure of a polynomial Jacobian property.

## An integral construction, not merely separate local solutions

Take mixed coordinates x,z=Y and set y=z+A, X=x+B. Preserving the two axes is equivalent to A(x,0)=B(0,z)=0. The form α=A dx+B dz must be closed. To send (x,g(x)) to (x,h(x)) with the same x, demand the pullback of α to z=h(x) be (g−h)dx. After that, the exact form

    d[x z(z−h(x)) Q(x)],   Q=−B(x,h(x))/(x h(x)),

corrects B to zero on the graph and does not change the pullback or the axis restrictions. The quotient defining Q is integral: B begins in degree two and h/x is a unit.

At mixed weight (i,j), i,j≥1, i+j=N≥3, the integral coefficient pairs satisfying ja=ib are multiples of (i/d,j/d), d=gcd(i,j). Their pullback to the graph is an integer multiple of the formal polynomial differential d(x^i h(x)^j)/d, where the d in the denominator denotes the integer gcd. The leading pullback coefficient is N/gcd(i,N). The gcd over all positive splits is

    gcd_{1≤i<N} N/gcd(i,N) =
      p if N is a pure power of a prime p,
      1 otherwise.

Indeed if N=p^v the minimum p-adic valuation is one; if N has another prime factor, for each p|N choose i=p^{v_p(N)}<N and remove the entire p-part. When a lower weight contributes at a later pure power N=p^v, its gcd has p-adic valuation at most v−1, whereas differentiation introduces a factor N. Therefore every such contribution there is divisible by p. These two facts allow an integral weight-by-weight construction: at each weight use a Bézout combination of its primitive rows, with the unique divisibility condition checked by I_p(g)−I_p(h). Infinitely many corrections are harmless because their orders grow. Conversely the same divisibility shows that the pullback of any such α must have zero pure-power register. This proves the parameter-preserving criterion over Z.

## Removing the parameter does not remove the global sign

Let F be an arbitrary equivalence preserving the axes. Its diagonal linear part and the normalized tangent to the third branch force both diagonal entries to be one integer unit ε, with ε²=1. If r(x) is its first output along the source graph, then r'(0)=ε. The relative closed form F*(X dY)−x dy has no constant or linear term and restricts to zero on the axes, so its pullback has zero pure-power register by the divisibility argument. The identities r h'(r) r'=(r h(r))'−r'h(r), xg'=(xg)'−g show that I_p(g) is the same as the register of r'h(r) at p. Total derivatives vanish at these slots.

For N=p^v, a term h_j r' r^j with j+1<N contributes a multiple of p there: use [x^(N−1)]r' r^j = (N/(j+1))[x^N]r^(j+1), where the ratio is p-integral and divisible by p. Terms j+1>N contribute nothing, and at equality the contribution is h_(N−1)ε^N≡h_(N−1)ε mod p. This proves the common-sign requirement. Conversely the linear map (x,y)↦(εx,εy) gives the prescribed common sign on the register, after which the integral parameter-preserving construction applies. The cohomological source of the mismatch is not independent jet failure but disagreement over the same integral linear-part choice.

## Exact number of integral classes with the same local classes

Fix a local equivalence class at every prime, arising from an integral crossing, and keep the axes ordered. If exactly r≥1 odd primes have nonzero registers, its fiber consists of exactly 2^(r−1) integral classes. If r=0 the fiber is a singleton; if infinitely many odd registers are nonzero the fiber has continuum cardinality. Indeed a local class permits one independent sign at each odd prime with nonzero data, while the integral equivalence identifies only the simultaneous flip. Every sign choice is realized integrally: an index N−1 with N a prime power belongs to exactly one prime, so choose the coefficient at that index with the required residue, independently at all indices. This gives the whole global gluing ambiguity, not just the two-prime example.
