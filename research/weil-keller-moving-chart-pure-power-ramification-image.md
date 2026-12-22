# Exact ramification image of a pure-power affine-chart Keller coordinate

December 22, 2026. Extends the concurrent [separated toric classification](https://github.com/eliottcassidy2000/math/blob/b502824f760126835aa447752ffeac91cdb79dcc/research/heraclitus-keller-complete-separated-toric-mate-classification.md) and [moving affine chart no-mate theorem](https://github.com/eliottcassidy2000/math/blob/fcdd1b5ce910d002888f459ad40e83c632bb575d/research/nemenyi-keller-moving-affine-chart-finite-pole-budget-classification.md) from constant Jacobian to an **exact set of every possible x-only Jacobian** in the pure-power rail. The same method also handles all nonlinear H with constant amplitude, and the full linear-H rail. In particular it constructs all mates for permitted monomial ramification exponents, not just necessary obstructions.

Write C0(x) for the nonzero moving affine slope and D0(x) for its translation; these are polynomials. All coefficients are complex, characteristic zero. Define the linear space of x-only Jacobians of P by
    Jx(P) = {J(x) in C[x] : there exists polynomial Q(x,y) with {P,Q}=J(x)}.
This is an image of a linear operator restricted to x-only outputs, not in general an ideal.

## 1. Pure power, any moving affine chart

Let N>=2, A(x) nonzero polynomial and B arbitrary polynomial, and
    P=B(x)+A(x)(C0(x)y+D0(x))^N.
A constant critical value or fixed root shift can be absorbed into B and D0; a nonzero leading scalar into A.

**Theorem.** If B is constant, or if A is NOT a polynomial Nth power (up to scalar), then Jx(P)={0}. Otherwise write A=E(x)^N (absorbing its scalar root), B nonconstant. Then exactly

    Jx(P) = C0 E B' · C[B].

Moreover for J=C0 E B' F(B), F in C[B] written as an ordinary scalar polynomial F(X), all polynomial mates are the particular polynomial

    Q0= sum_(ell=0)^deg F
       [N^ell / product_(j=1)^ell (1+jN)]
       F^(ell)(B) · T^(1+ell N),
    T=E(x)(C0(x)y+D0(x)),

plus an arbitrary polynomial in P. Here F^(ell) is ordinary differentiation in its single argument, and the empty product is one.

**Necessity.** First make the moving chart w=C0(x)y+D0(x), whose bracket Jacobian is C0(x), regardless of the x translation. A polynomial Q becomes G in C(x)[w], satisfying
    (B'+A'w^N)G_w − N A w^(N−1) G_x = J/C0.
At w=0 the coefficient gives B' q1=J/C0, where q1 is the w-linear coefficient. For J!=0, B' and q1 are nonzero. On indices i=1+ell N, the coefficient recurrence has no forcing after the first:
    (i+N) B' q_(i+N) = N A q_i' − i A'q_i.
Because G is polynomial in w, take the last nonzero q_i on this sequence. The recurrence then gives q_i^N=c A^i, c a nonzero scalar (differentiate the quotient to see that it is constant). Since gcd(i,N)=1, every valuation of A at a finite root is divisible by N. A is a polynomial Nth power, including its arbitrary complex scalar. This does not use a degree inequality.

Put T=Ew. In the (x,T) chart P=B+T^N, and write G in C(x)[T]. The bracket equation becomes
    B' G_T − N T^(N−1) G_x = J/(C0 E).
Write d_B=(1/B') d/dx on C(x), and f=J/(C0 E B'). The first forced coefficient is f; on i=1+ell N the recurrence iterates d_B with factors N/(1+ell N). Finiteness therefore requires d_B^L f=0 for some L. The kernel of d_B on characteristic-zero C(x) is C. Induction then gives f in C[B]: if d_B^L f=0, d_B^(L−1)f is constant; subtract the corresponding multiple of B^(L−1)/(L−1)! and continue. Thus precisely the stated divisibility and subring condition is necessary.

**Sufficiency and uniqueness.** The displayed sum is finite and is polynomial in x,y since B,E,C0,D0 are. Direct substitution in the chart bracket cancels all terms except B' f, and chart multiplication by C0 E restores J. For a homogeneous right side zero in the same chart, the coefficient at T^0 forces the 1-mod-N chain zero. So are the other nonzero residue chains by coefficient comparison below T^(N−1). The 0-mod-N chain starts at arbitrary q0(x), with q_(ell N)=d_B^ell(q0)/ell!. Finiteness forces q0 in C[B] by the same argument. The sum is the Taylor polynomial q0(B+T^N), i.e. a polynomial in P. These are all solutions. For the claim about all mates here we assume nonzero J and hence the proved Nth-power/nonconstant regime; no assertion about the centralizer in the excluded regimes is needed.

## 2. Exact monomial ramification exponent spectrum

Ask specifically for J=x^s, s a nonnegative integer. In the pure-power case with J!=0, the criterion gives
    x^s = C0 E B' F(B).
All factors are polynomials and the product has only the root zero. Hence each of C0, E, B' is a nonzero scalar times a monomial. Write C0=c0 x^k, E=e0 x^a, B=b0+b1 x^b with k,a>=0 and b>=1. The same root condition forces F(X) to be a scalar times (X−b0)^j, j>=0, because any root different from b0 has a nonzero preimage under B. Conversely choose the scalar to obtain J exactly and use the explicit Q0.

Therefore the exact nonempty spectrum of ramification exponents is the arithmetic progression

    s = k+a+b−1 + b j,   j=0,1,2,...

if the named three factors have this monomial/affine-monomial form; otherwise the spectrum is empty. D0 is unrestricted.

For example P=x³+x⁶(x²y−2)^3 has T=x²(x²y−2) and exactly s=6,9,12,... . At s=6 take Q=T/3; at s=9 take Q=x³T/3+T^4/4. Direct bracket yields x^6 and x^9. In contrast replacing x⁶ with x⁴ destroys the cube condition and yields no nonzero x-only Jacobian at all, not even a larger monomial ramification. At s=0 the classification reduces to k=a=0,b=1, consistent with the concurrent no-mate theorem.

## 3. Constant amplitude, arbitrary nonlinear H

If A is a nonzero constant, H degree>=2 and C0 any nonzero polynomial, B nonconstant, then

    Jx(B+A H(C0 y+D0)) = C0 B' · C[B].

If B is constant the image is zero, by evaluating at a critical point of H. For sufficiency put F=J/(C0 B') and define Q in the (P,w) coordinates by the scalar polynomial integral
    Q = integral from 0 to w of F(P−A H(v)) dv,
then evaluate w=C0y+D0 and P=B+A H(w). Holding P fixed when differentiating in w gives F(B), so the bracket in x,w is B'F(B), and the original bracket is J.

For necessity write G=Σ g_j(x) w^j in C(x)[w] and divide the bracket equation by B':
    G_w − A H'(w) d_B G = J/(C0 B').
Descending coefficient comparison at w^(j+deg H−1) expresses d_B g_j as a constant linear combination of higher coefficient functions and their d_B derivatives (indices >j; RHS has degree zero, whereas this compared degree is positive). This starts with d_B of the top coefficient zero. Inductively all higher coefficients lie in C[B], so integration of the polynomial in B and the constant kernel of d_B show g_j in C[B]. The original equation now forces the right side into C[B]. In that ring C[B,w]=C[P,w], a zero bracket forces the polynomial to be independent of w with P held fixed; hence again every mate differs from the displayed integral by a polynomial in P.

The monomial ramification spectrum is the previous progression with a=0, for arbitrary nonlinear H and moving translation.

## 4. Linear H rail

If H is linear nonconstant, P=B0(x)+L(x)y where L=a A C0 and a is the nonzero linear coefficient. Then Jx(P)=L(x) C[x]. Indeed for any high y-degree q of Q the leading bracket coefficient gives g_q proportional to L^q. Repeated subtraction of scalar powers of P eliminates all positive y-degrees. The remaining polynomial Q0(x) satisfies −L Q0'=J. This has a polynomial solution exactly when L divides J. In particular s=0 requires L constant, while for monomial L=c x^h all s>=h are available. These are exact images, not just bounds on possible ramification.

## 5. Exact checks and archive roots

For all k,a=0..3/4, b=1..4, N=2..5, j=0..5, 1,920 monomial image certificates were replayed using integer-scaled polynomials. The bracket is calculated in x,T coordinates, then multiplied by x^(k+a) for the actual moving chart.

```js
let cnt=0;for(let k=0;k<=3;k++)for(let a=0;a<=4;a++)for(let b=1;b<=4;b++)for(let N=2;N<=5;N++)for(let j=0;j<=5;j++){
 let L=BigInt(b);for(let z=1;z<=j;z++)L*=BigInt(1+z*N);
 let acc=new Map(),add=(u,v,c)=>{let key=`${u},${v}`,z=(acc.get(key)??0n)+c;if(z)acc.set(key,z);else acc.delete(key)};
 for(let l=0;l<=j;l++){let q=BigInt(N)**BigInt(l);for(let m=0;m<l;m++)q*=BigInt(j-m);for(let m=l+1;m<=j;m++)q*=BigInt(1+m*N);let X=b*(j-l),Y=1+N*l;add(X+b-1+k+a,Y-1,BigInt(b*Y)*q);if(X)add(X-1+k+a,Y+N-1,-BigInt(N*X)*q)}
 let s=k+a+b-1+b*j;if(acc.size!==1||acc.get(`${s},0`)!==L)throw Error([k,a,b,N,j]);cnt++
}if(cnt!==1920)throw Error(cnt);
```

Three fresh archive mechanisms:
- [THM3576 higher-exponent Belyi Keller collision tower](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/01-canon/theorems/THM-3576-higher-exponent-belyi-keller-collision-tower.md) distinguishes actual boundary exponent from a mere formal local map. The present J image gives an exact ramification exponent inventory for a different explicit chart.
- [Kaczynski's toric Tor exact involution](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/results/kaczynski_habiro_toric_tor_exact_involution_20261211.md) insists that actual monomial weights determine the successor, not a guessed marginal clock. Here the ramification progression comes from the exact polynomial factors in the moving chart.
- [Chan–Pak seven-adic alternating ladder](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/05-knowledge/results/kaczynski_chan_pak_alternating_ladder_exact_seven_folds_20261211.md) keeps the true critical value and exact regular versus fold image. Here the pure critical power yields a complete image subring, not just a bound on valid exponents.

The motivating peer results are the genuine no-mate classifications cited at the beginning; [Principia's stationary inverse-fiber gate](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) also distinguishes exact finite recurrence behavior from an uncontrolled uniform infinite gate. The termination of the derivative sequence here can be proved exactly, unlike the Collatz gate. No implication for Collatz is asserted.

Nonconstant amplitude with nonlinear H not a pure critical power remains outside this ramified-image classification (for constant J the independently stronger moving chart theorem applies). No general Jacobian conjecture proof is asserted.
