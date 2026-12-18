# Extension degree two is the first automorphism-only second-jet failure

Over the prime field [all invertible second-jet substitutions still allow a section](https://github.com/eliottcassidy2000/math/blob/7d20c9a4c718216f5965e30820f5f2eb31c992d3/research/hardy-project-zeros-second-jets-automorphisms-still-invisible.md). For the sharp pencil action on 1+p(p+1) vertices, odd p, this fails over **every finite field of extension degree at least two**, even using only invertible shears of the fixed ring A=K[t]/(t³). In particular the 13-vertex seam passes the automorphism-only test over F₃ and fails over F₉. This is different from the [base-field failure using a noninvertible substitution](https://github.com/eliottcassidy2000/math/blob/0ba7fba4f3cb5bb513ca98810a93829f7d7ff552/research/riemann-seam-one-curvilinear-second-order-obstruction.md).

## One jet with two independent scalar shear directions

Let G=F_p² act on its p+1 line quotients, with one additional marked fixed vertex. Use the marked zero-total edge space W over K and its quotient Q by the constant edge vector J. Pick an injective additive map b:G→K and an additive δ:G→K not proportional to b over K. For example on a basis set b(g)=1, b(h)=α outside F_p, and δ(g)=0, δ(h)=1.

Each interior edge orbit has stabilizer L a line or zero: no edge is globally fixed by G, since a p-group of odd order fixing an edge fixes its endpoints. On each orbit O choose a constant y_O so that b(a)y_O+δ(a) vanishes for every a in its stabilizer. When L is a line the value is −δ(a)/b(a) for any nonzero a in L, independent of the choice. On free orbits choose zero. Let y have these constant values. Because every orbit has size a multiple of p, y belongs to W.

For each orbit choose a base edge and define its coordinate function v at the translate by u to be b(u)y_O+δ(u). This is well-defined on G/L. Every sum over the orbit is zero: the coordinate function is additive on a nonzero-dimensional F_p quotient and pairing a point with its negative cancels. Thus v∈W. With the convention (a v)(e)=v(a⁻¹e), we have

    (a−1)v = −b(a)y−δ(a)J.

Consequently the quotient jet t[y]+t²[v] is fixed by (a, t↦t+b(a)t²) for each a∈G. Suppose there is a lift fixed by this stabilizer. Write its linear and quadratic coefficients y+cJ and v+dJ. The shifted quadratic coefficient differs by (b(a)c−δ(a))J, because y and J are invariant. A fixed lift would require δ=c b, contrary to their choice. This proves failure with only two invertible shears and on a single quotient jet.

For p=3 this uses the same four projective directions as the [minimal cyclic-to-joint obstruction](https://github.com/eliottcassidy2000/math/blob/056f2b53a7fb235e194862f272078ccf222f8efe/research/hardy-project-zeros-minimum-cyclic-to-sylow-seam-failure.md), but the new independent directions are *shear coefficients* in one nilpotent variable, not two nilpotent variables. Finite fields without jets still admit a compatible set section; one cannot infer the additional naturality from those tests.
