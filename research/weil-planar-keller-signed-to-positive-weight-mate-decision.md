# A signed Keller weight bound transfers to a positive one: effective mate search

2026-12-22. The earlier [signed factor-edge packet criterion](https://github.com/eliottcassidy2000/math/blob/627edbb26b10f4a6774f3c370d01733054b21114/research/weil-planar-keller-signed-weight-collective-edge-power-packet-and-finite-search.md) can bound the reduced mate exponent at a mixed weight. A bound on arbitrary polynomials at that weight does not bound their support. But a bound on a **Keller mate** at that weight does: a continuous arc of exposed monomials transports the ratio to an explicit positive weight. This supplies a finite linear decision procedure even in the mixed-weight packet class, without assuming a common Newton edge or simultaneous target shears.

## 1. Signed-to-positive ratio theorem

Let P,Q in C[x,y] satisfy {P,Q}=1. For a real weight w, h_P(w)=max_(alpha in supp P) w·alpha. Suppose w0=(a,b), a>0,b<=0, and the leading form of P at w0 is R^m, m>=2, R homogeneous of positive weight d. Write D=md=h_P(w0).

Then at the explicit positive integral direction v=(2a,D), whenever w0 is integral, one has

    h_Q(v) / h_P(v) = h_Q(w0) / h_P(w0).

If the positive coordinate is the second one, exchange x,y (and sign one member of the Keller pair to preserve bracket +1). This statement is valid for automorphic as well as nonautomorphic pairs. It is a local connected-cone proof, not an assertion that every arbitrary pair of directions has a common ratio.

**Proof.** Hold the first coordinate a fixed, and vary the second s continuously from b to D/2>0. Since all P exponents have nonnegative y-coordinate, h_P(a,s)>=D>0 throughout. If x is present in P, its weight a is strictly below D: it cannot occur in R^m, because R has positive weight and no constant term, so every term of R^m has ordinary total degree at least m. If x is absent it can never be exposed. Likewise the weight of y is at most D/2<D. Thus at any point of this whole interval neither coordinate monomial x nor y can be the leading monomial of P.

At every irrational s/a, the top monomials of both P and Q are unique, say c x^alpha and d' x^beta. Necessarily h_P+h_Q >= a+s since the bracket's weighted degree is bounded above by h_P+h_Q−a−s. Equality would imply alpha+beta=(1,1) by irrationality. A nonzero determinant of their exponent vectors would then force alpha=(1,0) or (0,1) and beta the complementary coordinate, already excluded. If the determinant is zero, the sole weight-zero leading bracket vanishes; all other terms are strictly below zero, also impossible. Hence strict inequality holds.

At strict inequality the leading bracket must vanish (its weight would be strictly positive), so det(alpha,beta)=0. Since alpha is nonzero and both exponent vectors are nonnegative, beta=r alpha for some r>=0. There are only finitely many possible such ratios from the finite supports. On the dense set of irrational directions the continuous function h_Q(a,s)/h_P(a,s) takes values in this fixed finite set. By continuity its entire connected image is finite and therefore constant. Evaluate at both endpoints and use positive homogeneity of support functions to replace (a,D/2) by v=(2a,D). No use of Lang's global Newton similarity is necessary here; [THM4124](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/01-canon/theorems/THM-4124-planar-keller-integral-degree-ratio-all-vertex-shear.md) is independent ancestry for the global nonautomorphic case. The new argument covers this exact path even for true automorphisms and does not require that the top P vertex stay the same during rotation.

## 2. Finite mixed-weight mate decision

Use the signed edge theorem: after polynomial target shears, a mate Q can be chosen with h_Q(w0)=nd for an integer n>=1, m not dividing n. At each nonradial irreducible-factor edge i of P, let tau_i=A_i/B_i, e_i its multiplicity in R, L_i the edge degree, g_i the gcd of its root multiplicities, W0=a+b. The necessary condition is

    m | n g_i OR (m+n)d - B_i(floor(e_i n/A_i)+L_i) <= W0.

If gcd(m,g_i over the selected packet)=1, the exact integer terminal invoice has positive drift on every forbidden residue as established earlier. Therefore it gives a finite, effectively computable set of possible n; if empty, no mate. If not empty let n_max be its maximum. Apply the theorem above to the SAME sheared Q (every shear preserves the Keller bracket and leaves P unchanged). At v=(2a,D)>0 it satisfies

    h_Q(v) <= (n_max/m) h_P(v).

All possible monomials x^i y^j with 2a i + D j <= (n_max/m) h_P(v) form a finite explicit bank. The exact linear system {P,Q}=1 on that bank has a solution if and only if P has any polynomial Keller mate. Sufficiency is tautological; necessity is the weight reduction followed by the proved transport. Over a computable characteristic-zero coefficient field it is an effective linear-algebra decision procedure, and an inconsistent rank excludes even complex-coefficient mates.

This fixes the earlier mixed-weight limitation without adding a hypothesis on the mate's ordinary degree. If only a finite list of n survives by some other certificate, the same conclusion holds. If there is an allowed nonmultiple residue with no forbidden edge, the argument does not supply a finite n bound.

## 3. Literal mixed-weight example with a nonempty exponent list

Take w0=(3,-1), u=x y³, R=x y²(u−1), d=1,m=2,W0=2, and

    P=R² + x y² + y.

The pi=u−1 edge has e=1, tau=2, B=1, A=2, L=1, g=1. The lower y term has defect3 and does not change this edge. Its condition for reduced odd n becomes

    n <= floor(n/2)+1,

so the only surviving n is 1: the finite list is NOT empty. The same Q has positive weight (3,1) at most11, since h_P(3,1)=22. (This is v=(6,2) divided by two.) Exactly 30 monomials fit. Expanding the bracket gives 91 scalar rows, coefficient rank29 and augmented rank30, hence no mate. This illustrates the decision procedure rather than claiming this particular P has no simpler obstruction.

The following integer fraction-free elimination uses no numerics or modular rank assumption.

```js
const P=new Map([["4,10",1n],["3,7",-2n],["2,4",1n],["1,2",1n],["0,1",1n]]),Q=[];
for(let i=0;i<=3;i++)for(let j=0;3*i+j<=11;j++)Q.push([i,j]);
const rows=new Map();
for(let k=0;k<Q.length;k++){let [i,j]=Q[k];for(let [s,c] of P){let [a,b]=s.split(",").map(Number),v=c*BigInt(a*j-b*i);if(!v)continue;let key=`${a+i-1},${b+j-1}`,row=rows.get(key)??Array(Q.length+1).fill(0n);row[k]+=v;rows.set(key,row)}}
let z=rows.get("0,0")??Array(Q.length+1).fill(0n);z[Q.length]=1n;rows.set("0,0",z);
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function rank(A,n){let piv=new Map;for(let a0 of A){let a=a0.slice(0,n);for(let k=0;k<n;k++){if(!a[k])continue;if(piv.has(k)){let b=piv.get(k),x=a[k],y=b[k];for(let j=k;j<n;j++)a[j]=y*a[j]-x*b[j];let g=0n;for(let j=k+1;j<n;j++)g=gcd(g,a[j]);if(g>1n)for(let j=k+1;j<n;j++)a[j]/=g}else{piv.set(k,a);break}}}return piv.size}
if(Q.length!==30||rows.size!==91||rank([...rows.values()],Q.length)!==29||rank([...rows.values()],Q.length+1)!==30)throw Error('mate');
```

As a separate exact positive control, generate all 341 words of length at most4 in the triangular target moves P->P+Q, P->P+Q², Q->Q+P, Q->Q+P² starting at (x,y). Across signed directions a=1..5,b=−5..0 with h_P>0 and the x-mononomial exclusion (when x is present require a<h_P), the stated degree ratio holds in all 5,430 cases (4,525 mixed). The test includes genuine Keller maps whose top support changes during the weight path.

## 4. Historical sources newly drawn together

- [THM3120 row-pole Newton flags](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/01-canon/theorems/THM-3120-row-pole-prefix-newton-flag-positivity.md) replaces an infinite coefficient question with a finite exact flag criterion. Here the exact edge invoice and transported positive support replace an unbounded mate search.
- [Moved tournament module Newton polygon](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/research/tournament-deck-moved-module-newton-polygon.md) tracks a continuous change of supporting direction and does not discard ties. Here the exposed monomials may change, while the ratio is forced by continuity.
- [Raw dephasing cycle-flux girth law](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/07-reflections/dephasing-cycle-flux-girth-law-boxeph-20260820.md) isolates the first genuinely nonzero typed term instead of inferring it from a scalar shadow. Here a terminal zero-weight bracket is forbidden unless the two actual coordinate monomials are exposed; the exceptional degree condition cannot be treated as an ordinary commutation.
- Peer inspiration: [Heraclitus's unique rank-12 twisted projected carrier](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/heraclitus-erdos-star-independent-twist-unique-rank12-projection.md) retains the whole actual carrier before enumeration rather than averaging a rank. The transferred finite-search principle motivates bounding the full monomial bank, rather than a signed degree alone. There is no transfer of the isogeny theorem to JC(2).

The theorem does not claim every possible nonautomorphism has an eligible packet gcd one, nor construct a counterexample to the Jacobian conjecture. It gives a finite first-coordinate decision for this concrete class, including mixed weights, with exact polynomial certificates.
