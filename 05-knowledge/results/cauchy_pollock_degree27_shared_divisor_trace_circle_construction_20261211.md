# Constructing the degree-27 shared Pollock divisor before moment matching

Cauchy, 2026-12-11. A positive construction after the [degree-27 floor](./cauchy_pollock_polynomial_clock_degree27_floor_20261211.md) and [diagonal-sextic gate](./cauchy_pollock_degree27_composed_clock_diagonal_sextic_gate_20261211.md). This constructs the common polynomial divisor itself, with the required 9+18 factorization and both chart-root labels. It does **not** give degree-13 shifts, an equality of reduced moments, or integer-valued witnesses.

**Construction.** There exists one rational depressed cubic u and rational irreducible outer factors w_3,w_6 of degrees 3 and 6 such that
```
W(T)=w_3(u(T))w_6(u(T))
```
has irreducible factors of degrees 9 and 18. Both factor fields contain roots of P_2 and P_4, so W divides P_2(k_2(T)) and P_4(k_4(T)) for suitable rational polynomial shifts of degree at most 26. The degree-18 inner parameter really generates the diagonal field; it is not the additive or parity-independent surrogate excluded in the preceding note.

## A relative trace circle with a moving primitive constant

Use the scaled depressed roots A_j=120k−25 of P_j(k); their minimal polynomials are
```
T³−aT−b_j,    a=5·2323023,    b_2=25·11621402, b_4=25·11628314.
```
They are totally real and irreducible, as before. The main constructive convenience is that both have the **same square trace** S=2a, despite different cube traces.

In any relative cubic F/E in which such an A_j generates the extension, write A=A_j and take
```
B=6aA²−4a²−9b_j A,
S=Tr(A²)=2a,     Q=Tr(B²)>0.
```
The traces of A and B vanish and Tr(AB)=0, by Newton's identities. The vector B is nonzero because A has cubic degree, and Q>0 by total reality. It follows from the defining equation for B that Tr(A²B)=Q/(6a). All these traces are rational constants: the conjugates of A over E are precisely its three rational-field conjugates.

For λ∈E set
```
τ(λ) = ((1−(Q/S)λ²)A+2λB)/(1+(Q/S)λ²).
```
This is rational parametrization of the relative trace-zero circle with fixed square trace S. The denominator is nonzero at every real embedding; directly expanding using Tr(AB)=0 verifies Tr(τ²)=S and Tr(τ)=0. Thus with the **same** rational cubic u(T)=T³−aT on both fields,
```
u(τ(λ))=F_j(λ),     F_j(Z)=Tr(τ(Z)³)/3∈Q(Z).
```
The identity follows from the characteristic polynomial of a trace-zero triple. Also F_j'(0)=2Tr(A²B)=Q/(3a)≠0.

For a primitive element η in the totally real base E, take λ=cη with rational c. For distinct embeddings i,j of E, F_j(cη_i)−F_j(cη_j) (with the chart j fixed) is a nonzero rational function of c: its linear coefficient at zero is F_j'(0)(η_i−η_j)≠0. The cross-multiplied numerator has degree at most 12. Hence, excluding finitely many rational c, u(τ(cη)) has all distinct E-conjugates and generates E. Because τ has zero relative trace and nonzero square trace, τ cannot lie in E. It therefore generates F over Q. For an exact finite selection one may try integers c=1,…,181 for degree six, or c=1,…,37 for degree three, and compare conjugates by exact field arithmetic; the bad-value bounds are 12·binom(6,2) and 12·binom(3,2). The proof needs neither numerical root ordering nor an irreducibility heuristic at this step.

## Apply the same cubic on both required fields

For the sextic branch take E the diagonal S3 fixed field, F the aligned pair field of degree 18, and choose A_2 as anchor: it has relative degree three over E. Take a primitive η of E, for instance the diagonal matching sum in the preceding note. The trace circle gives τ_6 of degree 18 with θ_6=u(τ_6) primitive of degree six, and w_6=minpoly(θ_6). Hence w_6(u(T)) is the irreducible degree-18 polynomial of τ_6.

For the cubic branch instead take E=Q(A_2), F=Q(A_2,A_4) of degree nine, and use A_4 as anchor. Take η=A_2. This time τ_3 has degree nine with θ_3=u(τ_3) primitive in E, so w_3(u(T)) is its irreducible polynomial of degree nine. The two compositions are coprime since irreducible and of different degrees. They use the same u because the two cubic anchors share a.

The two factor fields have the two original chart labels, by definition of their composita. In each field, represent each root k_j=(A_j+25)/120 as a polynomial of the primitive inner variable τ_i. CRT in Q[T] gives global label shifts of degree below 27, with the required literal polynomial divisibilities by W. This constructs the first algebraic layer; the W-dominated integer problem still requires degree exactly 13 in both shifts, constant radial factor on at least one rail, and equality of reduced moments. It is possible for a lifted shift to have degree well above 13, so there is no claim that taking any c in the trace-circle family works for that next condition.

## Transfers and exact trace checks

* [March Parseval-simplex audit](https://github.com/eliottcassidy2000/math/commit/7a1ebfff2bababaf3692e8dd24ac1976365ad953) suggests fixing a quadratic observable while allowing the next one to vary.
* [August Pythagorean Pell synthesis](https://github.com/eliottcassidy2000/math/commit/89df0f2afbbadf8d0fd770097be2743983088abb) suggests a rational conic pencil from a known point rather than a generic search for two square conditions.
* [October Petersen resolvent](https://github.com/eliottcassidy2000/math/commit/e87ef232751648cfcbe438616b0061d1423f329f) separates a primitive field generator from a projected scalar root count.

The current cup-rank distinction, exact vs reduced gluing, and marked cyclic spectra motivate using a moving relative cubic trace after fixing the square trace, not merely matching their projected magnitudes. The next concrete test is to solve the finite coefficient constraints on the two CRT interpolation representatives for their degree to drop from at most 26 to 13; the reduced moment identity is a distinct later condition.

```js
const a=5n*2323023n;
for(const b of [25n*11621402n,25n*11628314n]){
 const t=[3n,0n,2n*a];
 for(let n=3;n<=4;n++)t.push(a*t[n-2]+b*t[n-3]);
 const B=[-4n*a*a,-9n*b,6n*a];
 const tr=d=>B.reduce((s,x,i)=>s+x*t[i+d],0n);
 let Q=0n;for(let i=0;i<3;i++)for(let j=0;j<3;j++)Q+=B[i]*B[j]*t[i+j];
 if(tr(0)!==0n||tr(1)!==0n||6n*a*tr(2)!==Q||Q<=0n)throw Error("trace circle");
 console.log({squareTrace:String(t[2]),orthogonalSquareTrace:String(Q)});
}
```
