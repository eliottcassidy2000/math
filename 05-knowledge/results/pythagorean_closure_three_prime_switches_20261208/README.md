# Two legs, closure, and a third physical clock

This extends the [73-path one-arc bank](../physical_binary_ternary_prime_clock_20261208/README.md), [19/37 phase geometry](../prime_clock_orientation_19_37_20261208/README.md), and [Moore pentagon fillings](../moore_pentagon_fillings_smooth_simplex_20261208/README.md).

## Two real switches, then the wrap

The first seven-vertex pair has masks 1716652 and 1716524 (differ in bit seven), with (H,Q)=(73,1088) and (73,1028). There is a second seven-vertex single-arc pair: masks 191975 and 191971 (bit two, the pair (1,2)) have (H,Q)=(77,1108) and (77,1048). As before Q counts ordered two-covers, including either empty slot. These are verified directly by the replay, not by counting modular profiles alone.

Use L copies of the 73 bank, K copies of the 77 bank, and a transitive tail of a vertices. Flip b and c copies respectively. The two endpoint vertices of the outer wrap, joined with their single reversed seam, give the exact count

    N = A + R,
    A = 73^L 77^K,
    R = 2^a · 1088^(L−b) 1028^b · 1108^(K−c) 1048^c.

The wrap does not solve a norm equation; it adds the ordinary and ordered two-cover readings exactly.

## There are now independent controls mod 19, 37, and 27

The three unit groups have base-2 log lengths 18, 36, and 18, respectively. The four responses have logs

    Q       mod 19   mod 37   mod 27
    1088       16       13        3
    1028        1       21        1
    1108       14       19        0
    1048       13       28       14

Subtract the mod-37 log from the mod-19 and mod-27 logs (each difference mod 18). The appended tail disappears; the two switch vectors become (−23,−10) and (−10,5). The determinant is −215≡1 mod 18. Therefore for any L,K≥17 there is exactly one setting with 0≤b,c<18 and 0≤a<36 for each triple of unit residuals: first invert the 2-by-2 matrix mod 18, then set the common address via a mod 36. This covers all 11,664 unit triples with the **same** center A.

## The low ternary digits lock, then the tail controls every higher digit

After choosing a,b,c, add 36j tail vertices. This keeps all three initial modular readings. For distinct j,k≥0 the lifting-the-exponent lemma gives

    v₃(R_j−R_k) = v₃(2^(36·|j−k|)−1) = 3+v₃(j−k),

because the residual is a unit at 3. Consequently j→(N_j−N_0)/27 is an isometric bijection on residue classes modulo every 3^r. In particular a good setting for the first three ternary digits can be lifted to any number of higher ternary digits while leaving both prime addresses unchanged. The first three digits are genuinely locked after the first round, not correctable by that tail alone.

One can even remove the unit-residual qualification for the *target*. Choose L from {17,18}; since 77≡1 mod19 and 73 has distinct powers on those two exponents, avoid A≡N mod19. Choose the parity of K to avoid A≡N mod3 (73≡1 and 77≡−1); there are two options of each parity in {17,18,19,20}. The two options differ by 2 and give different centers mod37, because 77≡3 and 3²≠1 there. Avoid A≡N mod37. The unit selector and the tail lift then hit any prescribed residue modulo 19·37·3^r for every r≥1. These are all-orders physical modular statements, not absolute coverage.

## What the triangle analogy really says

A primitive positive Pythagorean triple has two integer parameters u,v; choosing u,v gives the legs 2uv and u²−v², with the hypotenuse forced to be u²+v². Conversely fixing the hypotenuse asks for a physical point on the matching integer circle, not just two independently chosen modular projections. Berggren's tree makes exact moves by preserving that quadratic equation and primitivity. Here the two switch directions form a unimodular matrix **in the phase quotient**, and closure at height N instead means R=N−A as an equality of integers. There is no inherited quadratic invariant guaranteeing that last step. Even after center switching among eight settings, the residuals are supported on the finite prime set of the four Q's and 2. Varying the tail can match more ternary digits while making the count larger, not closer to N.

The bank does nonetheless carry an actual Euclidean norm shadow. On the older 73-only branch (L copies, b switched), Gaussian multiplication gives

    73^L = |(3+8i)^L|²,
    R = |(1+i)^(a+6L−4b) (1+4i)^(L−b) (1+16i)^b|².

Both legs of the construction thus live in Gaussian norm arithmetic. Their **sum** is automatically a four-square length, not necessarily a two-square length. The very same bank gives 2129=23²+40² and 1161=27·43, where the latter is not a sum of two squares because its 3-adic valuation is odd. Both are exact Hamiltonian counts from one seven-vertex bank and an outer wrap. At the lower prime addresses there is a similar local/global divide: every nonzero target modulo 19 and 37 is a sum of two squares (respectively a field norm and a split product), whereas 19 cannot itself be an integer sum of two squares and 37 can. This is why closing an integer triangle is a useful analogy for absolute placement, not a replacement for it.

At the level of a single tournament triple, two directed edges x→y→z leave a third edge that determines closure: z→x gives a directed triangle, x→z gives a transitive triple. This is an exact three-relation reading and does not turn the space of n-vertex tournaments into a two-dimensional manifold.

## Why the five and the Moore cutoff have different causes

For a convex regular polyhedron with p-gon faces and q faces per vertex, positive angular defect is 1/p+1/q>1/2. With p,q≥3 this gives (3,3),(3,4),(4,3),(3,5),(5,3): one self-dual case and two dual pairs. This is the literal 1+2+2 classification. Gauss–Wantzel is a separate **constructibility** filter. The constructible odd-prime regular faces that fit the defect inequality are 3 and 5; constructible 17- and 257-gons, the very primes in the response factors, cannot fit with q≥3. A sixth Fermat prime would not generate a sixth Platonic solid. Pollock imposed a different exactness test: e.g. additive representability by five tetrahedral or seven octahedral numbers, not a count of solids or a consequence of Fermat primality. See [Sums of seven octahedral numbers](https://arxiv.org/abs/1509.04316).

Degree two is genuinely infinite **when the diameter may grow**: C_(2D+1) attains the Moore bound for every D. Degree three gives only the complete graph K₄ (diameter one) and Petersen (diameter two); [Damerell's theorem](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/on-moore-graphs/7493026A705CB99FF75E46AE47FB06AA) rules out noncycle Moore graphs at diameter at least three. At fixed diameter two, degree two only gives C₅, and the degree-57 case is still open. A Moore neighbourhood's first two layers count the independently available branches; equality demands that their routes pack globally without premature coalescence. This gives a comparison for the tournament task: modular branch availability is now proved, while global closure is still a distinct theorem to obtain.

Next constructive target: replace the expensive common tail by different marked readers that preserve the three modular readings but traverse a bounded interval in absolute height. The modular matrix above is invertible; the missing move is the interval-preserving analogue of a primitive Berggren step.
