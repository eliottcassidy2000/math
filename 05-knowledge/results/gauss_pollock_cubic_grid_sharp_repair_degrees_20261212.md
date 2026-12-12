# Exact correction degree for the Pollock cubic grid

2026-12-12. This refines [Cauchy’s first-digit obstruction](./cauchy_pollock_depth3_cubic_disc_rigid_normal_form_20261212.md). For the normalized full 3×3 grid, the modular composition equation cannot be repaired even if both first correction polynomials are allowed degree **five**. The minimum maximum degree is **six**, and the second reader can then be corrected by a constant. With either reader fixed, the other repair has minimum degree **eight**. These are sharp relaxed interpolation thresholds, not lifts in the actual depth-three chart (where each correction has degree at most four). The one-simple residual shape and Pollock’s conjecture are not resolved here.

## The nine-site quotient

Work over any characteristic-three residue field containing the grid, or equivalently in the quotient over F₃. Put
```
P=1+L², X₀=(1+L)P, Y₀=(1−L)P,
H=L⁹+L⁵+L+2=(X₀)³−(X₀)²+2.
```
The nine grid digits are the roots of H. They are simple: H′=1+2L⁴=(1−L²)(1+L²); at L=±1 and at P=0, H=2. For the integral chart polynomials C_j(W)=−40W³+25W²+32259W+2j, let
```
E=(C₂(X₀)+C₄(Y₀))/3 mod 3 = L⁸+2L⁶+2.
```
These exact identities use the displayed integral lifts. With X=X₀+3A and Y=Y₀+3B modulo 9, Taylor expansion gives the corrected residual E+2X₀A+2Y₀B. It vanishes on the nine sites iff it is divisible by H, including when any representatives of the nine digits are lifted to characteristic zero. The last statement holds because the original uncorrected composition sum vanishes identically modulo 3, before any choice of a lifted digit.

## The extra obstruction and the repair

Cauchy’s leading term rules out degree at most four in both corrections. Increasing the cap to five lets the variable terms reach degree eight, so the leading term alone no longer suffices. But the corrected residual still has degree at most eight, so it would have to be the zero polynomial. Every variable term is a multiple of P, whereas E mod P = 1. This is independent of the leading term.

With cap six, write E+2X₀A+2Y₀B=cH. Reduction modulo P fixes c=2, since H mod P=2. Take
```
A=L⁶+2L⁴+2L³+2L, B=1.
```
Direct substitution gives exactly 2H. Every other repair in the same degree cap is (A+(1−L)Z,B−(1+L)Z), for a polynomial Z of degree at most five. Indeed the difference equation, after dividing by P, has coprime linear coefficients. Thus there are 3⁶ repairs over F₃ at cap six and q⁶ over F_q of characteristic 3. The count includes all pairs of polynomials, not only their solutions up to a simultaneous chart equivalence. Exchanging L and −L interchanges X₀ and Y₀ and leaves E and H invariant, so the result also holds with the constant placed on the other reader.

For a single reader, X₀ and Y₀ are both units modulo H (at their zeros H=2). Therefore the correction on that reader has a unique representative of degree <9. For the X correction its ascending coefficients are [2,1,1,1,0,1,0,1,2]. Its reflected polynomial is the Y correction. Both have degree eight, so allowing seven instead cannot work. The following replay verifies the three sharp thresholds via explicit certificates, without reliance on numerical interpolation.

## Three obstruction coordinates

This calculation works for any prescribed reduced residual F of degree at most eight on the same grid. For both correction caps four, the image is exactly P times the polynomials of degree at most five: (1+L) and (1−L) with coefficient caps four span all polynomials of degree ≤5 (subtract a suitable constant multiple of 1−L so the remainder vanishes at −1, then divide by 1+L). So the exact obstruction consists of the coefficient of L⁸ and the two coefficients of F mod P. The three tests are independent since removing an L⁸ term and then adjusting a remainder of degree at most one can set them arbitrarily. At cap five only F mod P remains; at cap six it is F mod P *modulo the constant line*, since one may add a scalar multiple of H and H mod P=2. At cap seven both readers together span all readouts modulo H: their image before reducing is P times all polynomials of degree ≤8, and P is invertible modulo H. Thus the successive image ranks on the nine-site space are 6, 7, 8, 9 for caps 4, 5, 6, 7. In particular cap six repairs the Pollock residual because its remaining quadratic remainder is constant, not because all nine-site residuals are already correctable.

```js
const F=x=>(x%3+3)%3, add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0)),sc=(a,k)=>a.map(x=>k*x);
function mul(a,b){let q=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)q[i+j]+=a[i]*b[j];return q;}
function div(a,b){let r=a.map(F),q=Array(Math.max(0,a.length-b.length+1)).fill(0),inv=b.at(-1)===1?1:2;for(let i=q.length-1;i>=0;i--){q[i]=F(r[i+b.length-1]*inv);for(let j=0;j<b.length;j++)r[i+j]=F(r[i+j]-q[i]*b[j]);}return [q,r.slice(0,b.length-1)];}
const P=[1,0,1],L=[1,1],M=[1,-1],X=mul(P,L),Y=mul(P,M);
const exact=(W,c)=>add([2*c],add(sc(W,32259),add(sc(mul(W,W),25),sc(mul(mul(W,W),W),-40))));
const raw=add(exact(X,2),exact(Y,4));if(raw.some(x=>x%3))throw Error('not integral');
const E=raw.map(x=>F(x/3)),H=add([2],add(mul(mul(X,X),X),sc(mul(X,X),-1))).map(F);
const Q=div(sc(add(sc(H,2),sc(E,-1)),2),P);if(Q[1].some(Boolean)) throw Error('P');
const test=(p,x)=>p.reduceRight((a,v)=>F(a*x+v),0);
const B=F(2*test(Q[0],-1)), A=div(add(Q[0],sc(M,-B)),L);
const out=add(E,sc(add(mul(X,A[0]),sc(Y,B)),2));
if(A[1].some(Boolean)||out.some((x,i)=>F(x)!==F(2*H[i])))throw Error('lift');
console.log({E,H,rem:div(E,P)[1],Epm:[test(E,-1),test(E,1)],Hpm:[test(H,-1),test(H,1)],A:A[0],B});
const one=[2,1,1,1,0,1,0,1,2];
if(div(add(E,sc(mul(X,one),2)),H)[1].some(Boolean))throw Error('one-sided lift');
if(one.at(-1)!==2||E[8]!==1||div(E,P)[1].join()!=='1,0')throw Error('sharpness data');
```
