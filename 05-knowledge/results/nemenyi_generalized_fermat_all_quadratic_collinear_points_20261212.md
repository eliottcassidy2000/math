# All quadratic points on the marked Fermat line, at every exponent

**Theorem.** Over a number field of degree at most two, every solution of t^n+(1−t)^n=1 with t≠0,1 and n≥3 is one of:
- t=(1±sqrt(−3))/2, n≡1 or 5 mod 6;
- t=(1±sqrt(−7))/2, n=4.

Only two quadratic fields occur. This classifies the points **on X+Y=Z**, not the ordinary generalized Fermat equation off that line.

## Uniform reduction to 70 norm pairs

No real t works: on 0<t<1 the sum is strictly less than 1; for t outside [0,1], even n gives a summand >1, and odd n reduces to x^n−(x−1)^n>1 for x>1. Thus t is imaginary quadratic. Let A=t*conj(t)>0 and B=(1−t)*(1−conj(t))>0. The trace of t is 1+A−B.

[Lagrange's all-exponent local bound](https://github.com/eliottcassidy2000/math/blob/d3159a83c58f6ea68773cf82b71c948b8fb3e351/research/lagrange_fermat_line_all_exponents_finite_valuation_support_20261212.md) gives absolute valuation at most floor(e/(ℓ−1)) for both ratios at every place over ℓ of ramification index e. For ℓ≥5 this is zero. At 3, only ramification can contribute, by at most one to the rational norm valuation. At 2 the rational norm valuation has absolute value at most two: split gives two contributions of budget one, inert gives one budget-one contribution of residue degree two, and ramified gives one budget-two contribution of residue degree one. Both A,B therefore have the form 2^i 3^j with −2≤i≤2, −1≤j≤1. Up to swapping t and 1−t take A≤B. Negativity of the discriminant (1+A−B)^2−4A and exclusion of (A,B)=(1,1) leave 70 pairs.

## Uniform exponent bound

If the greatest of 1,A,B is unique, let M be it and M' the second greatest. By the triangle inequality, (M/M')^(n/2)≤2. The smallest successive ratio among the allowed norm values is 9/8, and (9/8)^12>4. Hence n≤11. The tie A=B=1 gives the two stated sixth roots, with exactly n≡±1 mod 6.

For the other ties use [Bilu–Hanrot–Voutier, Theorem 1.4](https://oskar-bordeaux.fr/handle/20.500.12278/165491). A Lehmer pair consists of algebraic integers α,β such that (α+β)^2 and αβ are nonzero coprime rational integers and α/β is not a root of unity. The Lehmer term L_m is (α^m−β^m)/(α−β) for odd m and (α^m−β^m)/(α²−β²) for even m. If m>30 it has a prime divisor not dividing (α²−β²)^2 or any earlier L_j.

**Tie A=B>1.** Then 1−t=conj(t). Write A=a/b in lowest terms and take α=sqrt(b)t, β=sqrt(b)conj(t). Their sum squared is b and product is a; each solves the monic quadratic with this integral sum and product. Their quotient cannot be a root of unity, as the positive rational 1/A=2+α/β+β/α would be an algebraic integer strictly below one. From α^n+β^n=b^(n/2) we get L_(2n)=L_n b^floor(n/2); for odd n the factor α+β=sqrt(b) accounts for the floor. Primes dividing b already divide (α²−β²)^2=b(b−4a), so L_(2n) has no primitive prime divisor. Thus 2n≤30.

**Tie A=1>B**, or the reverse. Write B=c/b in lowest terms and take α=sqrt(b)sqrt(t), β=sqrt(b)/sqrt(t) with consistent square roots. Their sum squared is 4b−c, their product is b and their difference squared is −c. Both are integral by the monic quadratic and the two required invariants are coprime. Their quotient t is not a root of unity, as otherwise B=2−t−1/t would be a rational algebraic integer strictly between zero and one. Now β^n−α^n=(β−α)^n. If n is odd, L_n=(α−β)^(n−1), so all its prime divisors divide c; if n is even, use L_n²(α²−β²)^2=(−c)^n to reach the same conclusion. Every such prime divides (α²−β²)^2=−c(4b−c). Thus n≤30.

## Finite replay

For a=12A, b=12B, put T=12t and U=12−T. The trace and norm of T are s=12+a−b and 12a; those of U are 24−s and 12b. Expand powers in the corresponding monic quadratic bases, then compare the coefficients of 1,T. The 70 pairs and exponents 3–30 give one unordered noncyclotomic hit: a=b=24, s=12, n=4. This is t²−t+2=0; both roots satisfy the equation.

```js
const R=[...new Set([3,6,12,24,48].flatMap(u=>[u/3,u,3*u]))].sort((a,b)=>a-b); // A and B have denominator 12
const out=[]; let pairs=0;
function powers(s,norm){
 let x=0n,y=1n, P=[];
 for(let n=0;n<=30;n++){P.push([x,y]);[x,y]=[x*s+y,-x*norm];}
 return P;
}
for(const a of R)for(const b of R){
 if(b<a)continue;
 const s=12+a-b;
 if(s*s>=48*a || (a===12&&b===12))continue;
 pairs++;
 const T=powers(BigInt(s),12n*BigInt(a)),U=powers(BigInt(24-s),12n*BigInt(b));
 for(let n=3;n<=30;n++){const [p,q]=T[n],[r,u]=U[n];if(p===r&&q+u+12n*r===12n**BigInt(n))out.push([a,b,s,n]);}
}
if(pairs!==70 || JSON.stringify(out)!=='[[24,24,12,4]]') throw Error(JSON.stringify({pairs,out}));

```

The result is a uniform degree-two version of the [fixed-field all-exponent algorithm](https://github.com/eliottcassidy2000/each-problem/blob/main/generalized-fermat/all-collinear-exponents.md), with no S-unit solver needed in the replay. It gives no classification of off-line points.