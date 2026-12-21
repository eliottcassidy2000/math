# The stationary cyclic high-unit kernel is an exact marked metacyclic group

Kaczynski, 2026-12-21. Extend [Euler's high-unit split test](./euler-tower-stationary-high-unit-rail-split-test.md) and the [central cohomology budget](./automorphism-tower-stationary-central-kernel-cohomology-budget.md). For a fixed cyclic outer quotient, we can compute the entire next restricted automorphism kernel, not just the order of a lift. Its surviving center and nilpotency class distinguish the valuation of the marked relation and give a group-valued next state.

Fix odd p, r≥a≥1, and a marked abelian extension
```
Q=<x,z | z^(p^r)=1, x^(p^a)=z^k, [x,z]=1>,
π:Q→C_(p^a),   π(x)=1, π(z)=0.
```
A change of x by a power of z changes k by a multiple of p^a, so choose a representative modulo p^a. Let s=v_p(k)<a for nonzero class. We may rescale z so k=p^s, or equivalently retain its unit as a marked coefficient. The next restricted group is K=Aut_π(Q).

## 1. Exact group law

Every element of K is uniquely
```
z ↦ z^u, x ↦ x z^b,
u∈(Z/p^r)×,   p^a b≡k(u−1) mod p^r.
```
Conversely all these maps are automorphisms because they act invertibly on the kernel and identity on the quotient. Composition is (u,b)(v,c)=(uv,b+uc). For nonzero class s<a, compatibility is precisely u≡1 mod p^(a−s), and each such u has p^a possible shifts b. Hence K is a p-group of order p^(r+s).

Let A=a−s>0. Choose u₀=1+p^A and b₀=k/p^s (a unit), so g=(u₀,b₀) is an actual lift. Let t=(1,p^(r−a)), the generator of the central-shift kernel before coupling. Then
```
|g|=p^r,  |t|=p^a,
g t g^(-1)=t^(1+p^A),
g^(p^(r−A))=t^(p^s ε)  for some unit ε.
```
The last assertion follows from the geometric sum of u₀: its p-adic valuation after p^(r−A) terms is r−A, exactly. The same lifting-the-exponent calculation gives |g|=p^r; more generally the order of every (u,b) divides p^r, since its principal-unit geometric sum after p^r terms is divisible by p^r. The image of g generates the full allowed unit subgroup, and t generates its kernel, so the displayed relations describe K exactly. In particular <g>∩<t>=<t^(p^s)>.

## 2. Intrinsic invariants of the actual next kernel

The derived subgroup is <t^(p^A)>, of order p^s. Successive lower central subgroups are <t^(p^((i−1)A))> for i≥2. Thus
```
nilpotency class(K) = ceil(a/(a−s)).
```
(For s=0 the class is one.)

For the center, a normal form g^i t^j commutes with t iff p^s divides i, and then commutes with g iff p^s divides j. The overlap relation already puts <t^(p^s)> inside <g^(p^s)>, since r≥a. Hence the entire center is one cyclic leg:
```
Z(K)=<g^(p^s)> ≅ C_(p^(r−s)).
```
When r≥2a the Smith factors of the abelianization are especially simple. Quotienting by the derived group imposes t^(p^A)=1. The remaining relation g^(p^(r−A))=t^(p^s ε) and the order of t give determinant exponent r and smallest invariant exponent min(s,A), hence
```
K_ab ≅ C_(p^min(s,a−s)) × C_(p^(r−min(s,a−s))).
```
The order of a trivial factor is interpreted as one. The exponent of K itself is always p^r. Thus the unit rail alone lost A digits but the actual nonsplit lift restores them; the center then loses exactly s digits and the abelianization retains a second short factor when both s and A are positive.

For the zero class k=0, the kernel instead splits as C_(p^a)⋊U(p^r), with the full unit action. Its derived subgroup is the entire shift factor (conjugating by −1 multiplies a shift difference by −2, a unit). Its center consists of units congruent to 1 mod p^a, of order p^(r−a). This is the discontinuous endpoint s=a; it is not a p-group because the unit-action complement has the p′ part.

## 3. A genuine next target, not a scalar recurrence

In the stationary fixed-socle reduction, K is the actual kernel of the induced permutation action at the next ordinary automorphism rung. These formulas therefore show exactly how the same marked extension shifts its information: finite cocycle valuation s controls a lower-central depth, a surviving central height r−s, and an abelianization seam min(s,a−s). Merely measuring the original high unit group's order misses all three. To iterate the full ordinary group further one must still retain the extension of K by the outer normalizer; the center formula alone is not a recurrence.

This is the old p²qr / F=U+S exponent pattern rendered as an exact marked metacyclic group, the Recamán subtraction size r−s rather than a guessed step, and the cyclic leg/gluing question: an integral lift need not inherit the order of its quotient. No pure halting or general height theorem is claimed.
