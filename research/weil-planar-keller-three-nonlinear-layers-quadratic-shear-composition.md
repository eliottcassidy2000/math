# Three nonlinear ordinary degree layers: the planar Keller map is an automorphism

2026-12-22, Weil. This advances [the two-layer shear and sum-free support theorem](https://github.com/eliottcassidy2000/math/commit/30330f939b05ed35f00c5892323365864c90a1ea). No new general solution of the Jacobian conjecture is claimed; no priority claim for this special normalization/classification.

**Theorem.** Let F:C²→C² be a polynomial Keller map normalized by F(0)=0, DF(0)=I. Suppose F−id has at most three nonzero ordinary homogeneous degree layers. Then F is an automorphism. More precisely, it is linearly conjugate either to a shear or to
```
(x+c y², y+u(x+c y²)²),  c u != 0.
```
The latter has exactly degrees (2,3,4). In particular every normalized planar Keller map with any other support of exactly three nonlinear degrees is a shear. This converts a whole collision spectrum into a finite exception, not a degree bound. For general background see [Borisov, Frameworks for two-dimensional Keller maps](https://people.math.binghamton.edu/borisov/documents/papers/Frameworks_EJC_final.pdf).

## Notation and elementary facts

Write F=id+H+K+L with shifted ordinary degrees a<b<c (so homogeneous vector fields of actual degrees a+1,b+1,c+1). Let D(V)=div V, J(V)=det DV, and [V,W]={V_1,W_2}+{W_1,V_2}, with {f,g}=f_x g_y−f_y g_x. The nine terms of det DF−1 occur at weights
a,b,c (divergences); 2a,a+b,2b,a+c,b+c,2c (quadratic terms).
Here J(L)=0 and [K,L]=0 always; choose linear conjugacy L=(0,P). Then [K,L]={K_1,P}. Binary homogeneous forms with Poisson bracket zero are powers of a common homogeneous form; if degrees coprime it is linear. A homogeneous vector field with J=D=0 is a shear, and two nonzero such shears have polarized bracket zero iff their directions coincide. These facts were proved in the earlier note. If the first coordinate of F is univariate then its derivative divides 1, so normalization forces F_1=x, and F_2=y+polynomial(x).

## I. Remove every support except (a,2a,3a)

All quadratic weight collisions are distinct except possibly a+c=2b. The only possible trace collisions are b=2a or c∈{2a,a+b,2b}.

**1. c not in {2a,a+b,2b}.** D(L)=0, so choose P=b_0 x^(c+1). If a+c≠2b, [H,L]=[K,L]=0, hence both first components depend only on x; done. If a+c=2b, then b≠2a (else c=a+b), so D(K)=J(H)=D(H)=0. Let K_1=f(x). Then J(K)=−(f')². The equation J(K)+[H,L]=0 forces H_1,y proportional to x^a if f is nonzero. But H is a homogeneous shear, whose nonzero first component is a power of one linear form; its nonzero y-derivative cannot be proportional to x^a. Thus f=0, then H_1,y=0, and done.

**2. c=a+b, b≠2a.** H,K have zero divergence and determinant. Both are shears, and both polarized brackets with L vanish. If they have the same direction, [H,K]=0 gives D(L)=0 and the shears combine. If independent, at least one must have L's direction: otherwise their nonzero first components in the vertical L chart are powers of independent linear forms, and P cannot depend on both. The shear along L has scalar x-power; the other is along a different direction with scalar a power of a form T not proportional to x. Then P is a power of T by the vanishing cross bracket. The condition D(L)+[H,K]=0 would equate a nonzero pure T-power with a nonzero multiple of x^a T^b or x^b T^a. Impossible (both exponents positive). Thus again shear.

**3. c=2b.** If b≠2a, H is a shear, and K+L satisfies the already-proved resonant two-layer theorem. Then [H,K]=0 combines them. Suppose b=2a, so c=4a. Here D(H)=0, D(K)=-J(H), [H,K]=0, [H,L]=[K,L]=0, D(L)=-J(K). If K_1=0, then J(K)=0, P depends only on x and H_1 depends only on x. Done. Otherwise gcd(2a+1,4a+1)=1, so K_1 and P are powers of one linear form, and [H,L]=0 gives the same for H_1 if nonzero. If that form is x, done. Otherwise choose it as y, preserving the vertical direction. Then
H=(s y^(a+1),u x^(a+1)),
K=(b_1 y^(2a+1), C x^a y^(a+1)+v x^(2a+1)),
where C=s u(a+1), b_1≠0, from D(K)=-J(H). In [H,K]=0 the x^a y^(2a) coefficient is a nonzero multiple of b_1 u (other monomials have x-exponents a−1 and 2a). Hence u=0. D(K)=0 follows, and K+L again obeys the two-layer resonant shear theorem; since its direction is vertical, K_1≠0 is impossible.

**4. c=2a (a<b<2a).** D(H)=D(K)=0, D(L)=-J(H), [H,K]=0. If a+c≠2b, then K also has J(K)=0 and [H,L]=0. If K is vertical its scalar is k(x), and [H,K]=0 implies H_1=h(x). If h nonzero then [H,L]=0 gives P_y=0, whereas J(H)=−(h')²≠0, contradiction. So H_1=0 and done. If K is not vertical, its first component and P are powers of K's scalar linear form. If it is x, [H,L] gives H_1(x) and done; otherwise choose that form as y, so K=(b_1 y^(b+1),0), H=(s y^(a+1),u x^(a+1)). The cross bracket forces u=0, so J(H)=0, whereas P_y is nonzero, contradiction.

It remains within case 4 to consider a=2s,b=3s,c=4s (the collision a+c=2b). Now J(K)+[H,L]=0. If K_1=0, K is a vertical shear and J(K)=0; the preceding vertical argument applies. Otherwise gcd(b+1,c+1)=1, so K_1,P are powers of a linear form. If it is x, write K_1=b_1 x^(b+1); D(K)=0 gives J(K)=−(K_1')². The equation J(K)+[H,L]=0 forces H_1,y=C x^a, C≠0, hence H_1=C x^a y+D x^(a+1). From D(H)=0 its second component is −Ca/2 x^(a−1)y²−D(a+1)x^a y+u x^(a+1). In J(H) the x^(2a−2)y² coefficient is −C²a(a+1)/2 nonzero, but D(L)=0, contradiction. If the form is not x choose it as y, so K=(b_1 y^(b+1),v x^(b+1)) and P=b_0 y^(c+1). Then J(K)+[H,L]=0 would force H_1,x proportional to v x^b y^(b−c). As b<c, v=0. Thus H_1,x=0, H=(s y^(a+1),u x^(a+1)); [H,K]=0 gives u=0, and J(H)=0 contradicts P_y≠0.

This exhausts every nonchain support.

## II. Solve the remaining chain (a,b,c)=(a,2a,3a)

Its equations are
D(H)=0, D(K)+J(H)=0, D(L)+[H,K]=0,
J(K)+[H,L]=0, [K,L]=0, J(L)=0.
Write H=(f,g), K=(k,G), L=(0,P).

### A. K must be vertical

Suppose k≠0. Since gcd(2a+1,3a+1)=1, k and P are powers of a common linear form. Choose it as x if proportional to x, otherwise as y, preserving vertical L.

If k=b x^(2a+1), P=c x^(3a+1), express H=x^(a+1)(f(t),g(t)), K=x^(2a+1)(b,G(t)), t=y/x. The equations J(K)+[H,L]=0 and D(H)=0 give G=λ f+β, λ=c(3a+1)/(b(2a+1))≠0, and g'=t f'−(a+1)f. Then [H,K]=0 becomes
```
[(2a+1)b t−aλ f−(2a+1)β] f'=(2a+1)b(a+1)f.
```
Degree comparison excludes deg f≥2, since the product f f' has uniquely largest degree. A nonzero constant also fails. If deg f=1, comparing leading terms gives λ f'=−(2a+1)b, so D(K)=0⇒J(H)=0. But H is then a homogeneous shear whose first component has degree one in t and total degree a+1≥2, impossible for a nonzero pure linear power. If f=0, G'=0 and J(H)=0, contradicting D(K)+J(H)=0 because b≠0.

If k=b y^(2a+1), P=c y^(3a+1), use t=x/y and H=y^(a+1)(f(t),g(t)). From J(K)+[H,L]=0 the second K component is y^(2a+1)(λ f(t)+β) with the same λ≠0. Now [H,K]+P_y=0 integrates exactly to
```
g = A f² + (β/b) f + λ t + γ,
A = a λ/[2b(2a+1)] ≠0.
```
The remaining divergence equation D(K)+J(H)=0, divided by y^(2a), reads
```
(2a+1)(λ f+β)−λ t f'
 +(a+1)[−A f² f'+λ(t f'−f)+γ f']=0.
```
If deg f=q≥1 then f²f' has degree 3q−1>q, uniquely maximal, contradiction. If f is constant, g=λ t+constant and D(H)=0 becomes f'+(a+1)g−t g'=0, impossible because aλ≠0. Thus k=0.

### B. Vertical K and L force a=1 in the nontrivial case

With K=(0,G), J(K)=0 gives {f,P}=0. If f=0 the whole map is a shear. Otherwise P and f are powers of a common form of degree gcd(a+1,3a+1)=gcd(a+1,2), so it is linear or quadratic. The remaining equations are
```
g_y=−f_x,  G_y=−J(H),  {f,G}=−P_y.
```
If f depends only on x, then P does too and the cross equation forces G_y=0, contradicting J(H)=−f_x². Hence for a common linear form choose it as y, so f=c_1 y^(a+1), g=u x^(a+1), P=b_0 y^(3a+1). Then
```
G=c_1 u(a+1)x^a y^(a+1)+v x^(2a+1),
c_1(a+1)y^a G_x = b_0(3a+1)y^(3a).
```
If a>1 the monomials in G_x have positive x degree and cannot match a nonzero pure y-power. For a=1 the equation forces v=0 and b_0=c_1²u; this is precisely the displayed composition of two quadratic shears.

It remains to exclude a squarefree quadratic common form, necessarily a=2t−1 with t>=1. After a linear change write Q=xy, f=c_1 Q^t, P=b_0 Q^(3t−1). Retain the vertical direction as v=(-β,α), with annihilator ℓ=αx+βy; any scalar in v is absorbed in G and P. The divergence-free H has a homogeneous Hamiltonian potential R of degree 2t+1, H=(R_y,−R_x). Thus f=ℓ(H)=D_v R. For vertical K=vG, the polarized bracket is {f,G}, the divergence of K is D_v G, and J(H)=det Hess R. The equations give
```
D_v R=c_1 Q^t,
{Q,G}=nonzero constant * Q^(2t−1)D_v Q,
det Hess R=−D_v G.
```
The bracket {Q,G}=yG_y−xG_x is diagonal on monomials; G has odd degree 4t−1, so no kernel. Since {Q,ℓ}=−D_v Q it follows exactly that G=C Q^(2t−1)ℓ, C≠0. Therefore
D_v G=C(2t−1)Q^(2t−2)(α² x²−β² y²).

If αβ≠0 and t>=2, take a direction w independent of v. The Hessian entries R_vv and R_vw are divisible by Q^(t−1), with R_vv/Q^(t−1)=c_1 t D_v Q coprime to Q. The determinant equation then forces R_ww divisible by Q^(t−1); hence all ordinary second derivatives are divisible by Q^(t−1). This implies each monomial of homogeneous R of degree 2t+1 has both exponents >=t+1 (differentiate twice in a variable if exponent>=2, otherwise twice in the other variable). Impossible.

For αβ≠0,t=1, write R=A x³+B x²y+C_0 xy²+D y³. D_v R=c_1 xy imposes B=3βA/α, D=βC_0/(3α), C_0=c_1/(2α)+3β²A/α². The Hessian determinant has coefficients 6A c_1/α on x², −2C_0 c_1/α on y² and zero on xy. Proportionality to α²x²−β²y² forces 3Aβ²=C_0 α², contradicting the nonzero c_1 term in C_0.

Finally if α or β is zero, interchange axes to take β=0 and absorb scalar α. Then R=c_2 x^t y^(t+1)/(t+1)+u x^(2t+1) with c_2≠0. Its Hessian determinant contains the nonzero monomial −2c_2²t²/(t+1) x^(2t−2)y^(2t), whereas the required determinant is proportional to x^(2t)y^(2t−2). The additional u term cannot cancel that monomial. Contradiction for every t>=1.

This completes the chain and the theorem. The shear inverse is direct; the sole nonshear form has polynomial inverse by undoing the two triangular quadratic maps.

## Structural archive and proof boundary

- [December two nonlinear layers and sum-free support](https://github.com/eliottcassidy2000/math/commit/30330f939b05ed35f00c5892323365864c90a1ea) is the exact base case used twice. Homogeneous collision positions cannot be treated as independent variables.
- [Homogeneous Pollock repeated cross gaps and pair sums](https://github.com/eliottcassidy2000/math/commit/70d3d4a36d67dea76819e1fd39dbe21d25948781) suggests separating the unique colliding quadratic weight from equality of individual monomials. Here it isolates the chain a,2a,3a rather than proving any Pollock statement.
- [Owner's translated AP CRT degeneracy](https://github.com/eliottcassidy2000/math/commit/3171a2f1e1b6621576e07b032f5067fa39ea2f50) and the peer's newly closed AP3 four-mark decimal rigidity motivate looking for an arithmetic progression in the support and reading its repeated collision separately. The Jacobian chain is an algebraic cancellation theorem, not the same model as the finite decimal carry constraint.

The degree support conclusion means a counterexample must have at least four distinct nonzero nonlinear ordinary degrees. Nothing in this proof bounds their largest degree, controls four-layer resonances, or resolves general JC(2).
