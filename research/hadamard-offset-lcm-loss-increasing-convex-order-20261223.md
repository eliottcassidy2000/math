# Consecutive offsets minimize every increasing convex loss tariff

Circular pass 30, directory 000192. The source square gate uses four nearby divisors; Shannon independently gave an exact average product/LCM loss law. We strengthen that average law to increasing convex order.

Let A be any k distinct integer offsets, and choose x uniformly modulo the finite prime-power periods relevant to A and the consecutive comparison B={0,...,k-1}. Ignore the finite exceptional actual x values where one x+a=0; equivalently use the finite residue formula below. Define
```
L_p(A,x)=sum_(h>=1) (n_h(x)-1)_+,
n_h(x)=#{a in A: x+a=0 mod p^h}.
```
This is exactly the p-adic valuation of product(abs(x+a))/lcm(abs(x+a)); terms vanish once p^h>diam A. Then for every nondecreasing convex real φ,
```
E φ(L_p(B)) <= E φ(L_p(A)).
```
By the CRT all prime losses are independent when x is uniform on the common period. Replacing one prime component at a time and conditioning on the others proves the same inequality for the log loss ∑_p log(p)L_p. Consequently consecutive offsets simultaneously minimize mean loss, every stop-loss expected excess E(L-t)_+, every nonnegative power >=1, and every positive exponential tariff. This is *not* ordinary stochastic order.

## Proof on the residue trie
For any finite rooted p-ary tree of cell counts, each parent count is the sum of its children. A uniform branch has cost sum g(n), g(n)=(n-1)_+, over visited nonroot nodes. At a node with n objects there is a recursively balanced tree: every child count is floor(n/p) or ceil(n/p), and every descendant is balanced in the same way. The residue trie of consecutive offsets is exactly such a tree (each class restricts to an arithmetic progression of step p^h). It suffices to prove this tree minimizes every increasing convex tariff for a fixed height H.

Let G_h(n,t) be E φ(t+cost) in a balanced tree of height h, now including its root g(n). Define the slice G_h for every integer n>=0, including zero nodes. Two properties:
(i) for fixed n, convex nondecreasing in real t;
(ii) increasing differences in (n,t); i.e. G_h(n+1,t)-G_h(n,t) nondecreasing in t. For (ii), couple the balanced child by a common uniform U∈{0,...,p-1}: the count q+1[U<r] for n=pq+r is nondecreasing in n. Recurse with the same independent U's at each level. Thus the entire cost is nondecreasing pointwise, and the increment of a convex φ between any two ordered costs increases in t.

We prove that G_h(n,t) is discretely convex in n. For h=0 this is φ(t+g(n)). For the induction extend G_(h-1) linearly in the first variable between integers, writing H(x,t); by induction H is separately convex and nondecreasing, and increasing differences persist under interpolation. The recursion is
```
G_h(n,t)=H(n/p,t+g(n)).
```
As n steps by one, x=n/p increases by a fixed step, while the step of t+g(n) is nonnegative and nondecreasing. Split each difference of H into the horizontal increment then the vertical increment. The next horizontal increment is no smaller by convexity in x and increasing differences with t; the next vertical increment is no smaller by convexity/monotonicity in t and increasing differences with x. This proves discrete convexity.

Now at an arbitrary node, induction replaces each subtree by the balanced one with the same child count, reducing the expected tariff at its specified starting t. Child costs then have form G_(h-1)(n_j,t+g(n)) with sum n_j=n. Discrete convexity makes their average minimal at balanced counts (replace any pair differing by >=2 with one unit transferred from the larger to the smaller). This proves the full tree inequality. At the first level omit the fixed root term; the same proof applies. Take H large enough for the distinct offsets to occupy singleton cells. QED.

**Strict difference from stochastic dominance.** At p=2, A={0,1,2,4} has loss distribution (0,2,3) with probabilities (1/2,1/4,1/4). B={0,1,2,3} has loss exactly one on every phase. Thus A has more zero-loss phases, but a larger increasing convex loss tariff. The proof does not confuse maximum, mean and tail probability. The theorem extends the mean law and is an exact all-prime result, not a square-gate undecidability improvement.

Archive: consecutive unit translates and finite differences (integrality at higher order), CRT remainder charges for moments (independent local mass), cyclic intermediate norm fibers by divisors (prefix split). Shannon's offset loss mean is the linear tariff case; our balanced branching convex proof handles the whole family at once.
