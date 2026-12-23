# Exact translation-invariant polynomial degree tariff

Circular pass 33, directory 000195. Source proof uses a trace-zero kernel larger than line degree to propagate zeros, and the p-group fixed-space bound for nullity monotonicity. We refine the local degree budget, not the global Lück limit.

Let F=F_q of characteristic p, W an additive subspace of size L=p^r, and V_d=polynomials of degree<=d<q, identified with functions on F. W acts by translation. Set P_W(t)=prod_(w∈W)(t-w), monic of degree L. It is invariant under W translations and is additive: induct on the dimension by adjoining one new vector b, using P_(W+F_p b)(t)=P_W(t)^p−P_W(b)^(p-1)P_W(t). Its roots are exactly W, so it identifies cosets of W with its additive image.

**Exact normal form.** Every invariant polynomial in V_d is Q(P_W(t)), with deg Q<=floor(d/L). For polynomial invariance from function invariance, subtract translates: degree<q and vanishes on F, hence zero as polynomial. Divide invariant polynomial by monic P_W; quotient and remainder are invariant by uniqueness. Remainder of degree<L is constant since it takes the same value at every w in W. Induction yields the normal form. Conversely all Q(P_W) are invariant. Thus the first nonconstant quotient signal is at precise degree L, and invariant dimension is floor(d/L)+1.

**Exact module decomposition, not only dimension.** Write d+1=aL+b with 0<=b<L. By monic division and the degree filtration,
```
V_d = [direct sum_{j=0}^{a-1} P_W^j V_(L-1)] ⊕ P_W^a V_(b-1),
```
omit the last term if b=0. Every summand is translation-stable. Evaluation of V_(L-1) on W is an isomorphism to the regular permutation module of W. This yields exactly a full regular blocks plus one partial block, no hidden integral or field extension needed. Each nonempty partial block has one invariant. Consequently the fixed-vector fraction bound dim V_d^W >=(d+1)/L is sharp iff L divides d+1; its exact excess is 0 when b=0 and (L-b)/L otherwise. For q=64, trace kernel L=32, d=16: a=0,b=17, fixed dimension 1, excess 15/32. At d=31 the block is exactly regular; d=32 first allows a nonconstant quotient signal.

For a nonzero single translation u∈W the precise Jordan structure uses the same decomposition with the cyclic subspace F_p u, L=p. Each full p block is the regular Jordan block, and the partial block V_(b-1) is one block of size b: Δ f(t)=f(t+u)−f(t) lowers degree by exactly one for nonconstant degree <p. This gives the entire Jordan block profile of each named translation, not just a fixed dimension.

**Two-axis use.** For a function on F×F represented with separate degrees d_x,d_y<q, imposing invariance under W_x and W_y independently gives precisely Q(P_(W_x)(x),P_(W_y)(y)), with separate quotient degree cutoffs floor(d_x/|W_x|),floor(d_y/|W_y|). This follows by applying the monic normal form coefficientwise in each variable. On a covered grid with line charts, a block-constant function therefore sees exactly this quotient tariff on each projected line, even if the quotients are additive images rather than subfields. This does not equate the entire fine-sheet solution space to a tensor-product code: nonconstant sheets must still be retained.

Archive: coherent dyadic tensor cover and ranked recursion, shared norm rank covers over comparison fields, clipped ternary spectral budgets. Shannon's fine-sheet rectangle interpolation controls the transverse budget; this theorem reads the *invariant projected line degree* and the complete local regular-module remainder, which is different information.
