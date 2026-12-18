# From the first twelve square-sum vertices to the 16–17–18 edge switch

This resumes the repo's [recovered three-chain history](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/atomic_descent_wedge_20261029/RECOVERY.md), [prime bracket and typed diagonal certificate](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/decoder_prime_square_20260925.md), and [odd-square reflection model for Dirichlet GRH](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/odd_square_windows_grh_reflection_20261208/README.md). The new connection to [Henriksson's source](https://hexagonmath.org/api/v1/works/2612.03876v1/source?path=main.tex) is the literal complement involution x↦25−x, together with a uniqueness filter on its edges.

## The node stage and the edge stage

The square-sum graph Q_12 has exactly the three archived paths:
```
10–6–3–1–8       2–7–9       11–5–4–12
```
The next three labels each have two edges. Vertex 13 joins 3 and 12; 14 joins 2 and 11; 15 joins 1 and 10. The first two joins connect the three paths. The third closes the unique cycle 15–1–3–6–10–15; the two off-cycle tails attach at 1 and 3. Hence the only way to turn that unicyclic graph into a spanning path is to delete 1–3, the **edge of sum 4** between the two attachment points. The endpoints of the resulting unique spanning path are 8 and 9.

Then the births switch from two contacts to one **edge of sum 25**:
```
new vertex       16   17   18
old endpoint      9    8    7
edge sum         25   25   25
leaves after    8,16 16,17 16,17,18
```
The first two extend the Hamilton path at its two ends. The third attaches at interior vertex 7 and creates a third compulsory endpoint. At 18 the putative next square sum 36 is precisely the excluded loop 18+18; the next admissible partner is 49−18=31. Thus the edge roles, not just the labels 16,17,18, encode the actual obstruction.

## The requested prime symbols really are oriented odd-square edges

For p in an odd-square bracket (L,U], the archived same-bracket multiple rule is equivalent to 2p≤U, and since U is odd this says **p<U−p**. In other words p is the smaller endpoint of its edge of sum U. Starting at the third bracket, 2(L+1)>U, so there cannot be another such prime. The actual marked edges are 2–7 and 3–6 of sum 9, and 11–14 of sum 25. They are not generic occurrences of the primes elsewhere in the repo.

This pinpoints how those seeds reach the later edges. The path 2→7→9→16 uses sums 9,16,25 in that order. The path 11→14→2→7→18 uses sums 25,16,9,25. The path 3→6→10→15→1→8→17 uses sums 9,16,25,16,9,25. These are actual named square-sum edges (the middle route into 17 uses the cycle before its Hamilton deletion); they implement the same reflections used as modular address moves in the earlier tournament GRH model. Unlike the abstract modular walk, no off-board vertex is needed for these three routes.

## Why the Selberg packet picks the first of the three edges

In the degree-25 construction put the prime location exponent x and the marked-count exponent z on the **cutoff-saturating line** x+z=25. This is the exponents' counterpart of the square-sum edge, imposed as a particular design choice: count times nominal location is on the N^25 scale. The paper does not require this line for all possible packets. On this line its four design conditions become:
```
2x>25        two marked primes lie past the truncated range;
z<4x/5       the available prime window beats the number to plant;
z<3x/5       the weighted marked packet shrinks;
z>x/2        its model zero lies strictly to the right of 1/2.
```
The last two alone give 125/8 < x < 50/3, which implies the first two. Thus **(x,z)=(16,9) is the unique integer edge on that line passing the filter**. Its two entries are the squared legs of 3–4–5, and that exact edge is the first one-contact extension of the square-sum path. The next two edges (17,8),(18,7) would put z/x below one half (and below the paper's stated right-half zero box). They are rejected by the same analytic half-line test that selected the 16–9 packet, though by itself that test is not a statement about graph Hamiltonicity.

## A second numerical bridge: the sharp next primitive triangle

Normalize the operative ratio inequality to b²/2<a²<3b²/5 with a<b. Among primitive Pythagorean triples the first is (3,4,5), and the next by hypotenuse is **(308,435,533)**. For a proof write the legs as u²−v² and 2uv with coprime u>v of opposite parity. Put t=v/u. The two admissible t intervals have endpoints, approximately, (0.317837,0.341999) and (0.490314,0.517638); these are obtained exactly by inverting 2t/(1−t²) at 1/√2, √(3/5), √(5/3), √2. For c≤533 we have u≤23. In the second band a fraction other than 1/2 differs from 1/2 by at least 1/46; neither side fits. In the first band, any fraction above 1/3 exceeds it by at least 1/69 and is out. The exact fraction 1/3 fails opposite parity. Below 1/3 and u≤21 the fraction is at most 1/3−1/63, below the band. For u=22 and 23 only v=7,u=22 fits. It gives the stated legs, and the ratio tests hold directly by squaring the integer legs. This is a classification for the normalized exponent filter, not a claim that the degree-25 proof itself works at degree 533².

Exact integer checks replayed all Q_n edges for n=12,…,18 and the four exponent inequalities on all integer pairs summing to 25. The paper reports a result for the full Selberg class; none of these bridges proves Dirichlet or automorphic GRH.
