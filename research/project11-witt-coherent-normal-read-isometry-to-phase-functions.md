# Coherent weighted traces give an exact phase atlas of the unramified tower

Extend [Euler's trace-one coherent family](https://github.com/eliottcassidy2000/math/blob/92cfe335fbca912ce7d0b018d2893e94868fdbbf/research/project11-witt-tower-weighted-trace-one-coherent-mark.md) and keep the degree-p layers. Let O_i/O_0 be the unramified tower of degrees p^i, let F be the relative Frobenius over O_0, and choose trace-compatible weights w_i with Tr_(i/i−1)w_i=w_(i−1) and w_0=1. There is one scalar retraction from evaluation at any named phase. Keeping *all* phases gives the following stronger statement.

## Every trace-one weight gives a normal coordinate system

Let d=p^i, let k_i be the residue field, and set δ=F−1 as a k_0-linear operator. In characteristic p, δ^d=0 and δ^(d−1)=1+F+⋯+F^(d−1). Therefore δ^(d−1) overline(w_i)=1. Applying descending powers of δ to a supposed linear dependence shows that the d vectors δ^j overline(w_i), 0≤j<d, are independent. The binomial change of basis gives independence of the translates F^j overline(w_i). Lifting the basis determinant shows the translates of w_i form an integral basis of O_i over O_0. The trace pairing for an unramified extension is unimodular, since it reduces to the perfect trace pairing of finite separable fields.

For g in G_i=Z/p^i, define the complete read
```
Φ_i(x)(g)=Tr_(i/0)(w_i F^(−g)x).
```
Its rows are the trace pairings with the normal basis F^g w_i. Hence it is an O_0-linear isomorphism to functions G_i→O_0 and preserves integral precision exactly: x is divisible by p^k iff all reads are. Frobenius becomes cyclic translation of functions.

## Inclusion is pullback; trace is fibre summation

If x lies in O_i, trace compatibility gives Φ_(i+1)(x) = Φ_i(x) pulled back along G_(i+1)→G_i. Conversely
```
Φ_i(Tr_(i+1/i)x)(g) = sum_(h maps to g) Φ_(i+1)(x)(h).
```
Indeed the sum of conjugates of w_(i+1) over one relative fibre is w_i. Combining the two exact identities produces a Frobenius-equivariant isometry of complete O_0-modules
```
completed union O_∞  ≅  continuous functions Z_p→O_0
```
with the sup norm on the right. The finite-stage functions are exactly the locally constant functions, and they are dense by compactness. This is an isometry of *modules*, not a claim that field multiplication becomes pointwise multiplication. The inverse limit under field traces becomes the inverse limit of the O_0[G_i] with the natural group-ring quotient maps (coefficients summed in each fibre), hence a free rank-one module over O_0[[Z_p]] in this chosen frame.

Thus there is no equivariant single-value retraction onto the constants, as Euler proved, but there is an equivariant marked phase bank. For unrestricted x at level i, the complete bank really costs p^i base-scalar values per digit: an arbitrary input ranges over a free rank-p^i module. Choosing a subset of phases recovers only that corresponding set of free coefficients. No unproved statement about recovering the released source input is used.

**Already named moments.** If Y and a quotient expression Q both belong to a fixed old stage O_j, the weighted retraction from a later layer to O_j preserves Q as well as Y^a Q, and is O_j-linear. Composing with the old trace therefore preserves the weighted quotient tests [of Lagrange](https://github.com/eliottcassidy2000/math/blob/2e9ecc354b1179392b0dfacdeb5559ae226ce71a/research/project11_shift_residual_witt_traces_exact_anchoring_and_singular_pair.md) exactly, including their singular branch. For genuinely new inputs the retraction is not multiplicative; this argument cannot compare a quotient of projected addresses with the projection of their quotient. That restriction and the choice of weight family remain essential. No claim about choosing a common arithmetic weight across distinct primes or constructing an absolute shtuka.

## Multiplication has a sharp nonlocality in the phase atlas

At any finite level of degree d, the bilinear scalar read B(x,y)=Φ_i(xy)(0)=Tr_(i/0)(w_i xy) is a perfect pairing since w_i is a unit. If the first input is known only through a subset of phase coordinates, any omitted coordinate gives a nonzero kernel vector modulo p and some y distinguishes it. Even adaptivity cannot save a coordinate in the worst case: choose y whose dual linear functional B(−,y) has coefficient 1 on *every* phase coordinate (exists by perfection). Even if y is supplied free, querying an arbitrary subset of individual phase values cannot compute that sum without all d. Thus the infinite phase atlas has no fixed finite neighborhood of input evaluations from which the product's identity-phase value is computable for arbitrary tower elements.

Likewise B(1,1)=1 and ker r_i is the orthogonal complement of 1. In every nontrivial layer that complement is nonzero and nondegenerate modulo p, so there are x,y with r_i(x)=r_i(y)=0 but r_i(xy) a unit. This states the obstruction for new inputs, not for expressions already defined on the marked base chart. It does not rule out compressed multiplicative reads on specially restricted packets.
