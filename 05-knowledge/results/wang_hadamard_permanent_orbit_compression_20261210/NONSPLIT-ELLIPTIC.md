# Wang: the nonsplit Paley quotient has an elliptic trace input

**Proved exact quotient formula.** This is the nonsplit counterpart
to the seminar's [split Gaussian/elliptic input](https://github.com/eliottcassidy2000/math/tree/b0db26ae283361d2fea712d6a4926108a3c51160/05-knowledge/results/wang_split_gaussian_elliptic_clock_20261210).
It reconstructs the entire two-orbit conference quotient from two
elliptic traces, with signs. It applies to every odd prime power
q≡1 mod 4, whether or not the odd torus half-order is a prime power.

Choose a nonsquare d in F_q, put η²=d in F_(q²), and use the
basis (1,η). Let T be the norm-one group and H=T² its odd-order
index-two subgroup. Let τ_q(c)=q+1−#E_c(F_q), where
E_c : y²=x³−cx. Use the representatives 1 and η at the two
H-orbits of projective points and transport them by H. The row-sum
quotient of the Paley conference matrix is

    M = [[a,b],[b,−a]],     a = −χ(2) τ_q(d)/2,     b = τ_q(1)/2.

In fact H acts freely on the projective points (an element fixing a
line is ±1, and H has odd order). The two chosen orbits differ
because the norm of 1 has square class +1 and the norm of η is
−d, a nonsquare. Symmetry gives identical off-diagonal sums;
multiplication by η has determinant −d and carries the first
orbit to the second, negating the diagonal character sum. As
before M²=qI, so τ_q(1)²+τ_q(d)²=4q in these conventions.

## Derivation without CM machinery

Parameterize T minus 1 by g=(u+η)/(u−η), u∈F_q. Writing
g=A+Bη gives A=(u²+d)/(u²−d), B=2u/(u²−d).
Then g∈H iff χ(u²−d)=1. Indeed a square root of g is
(u+η)/sqrt(u²−d); the norm of its denominator is u²−d if the
square root lies in F_q and its negative otherwise, giving norms
+1 and −1 respectively. Negating the square root does not change
its norm.

The first diagonal row sum is Σ_(g∈H)χ(B), with zero at g=1.
Insert the indicator (1+χ(u²−d))/2 of the square condition and
use Σ_u χ(u)=0. The result is χ(2)/2 times Σ_u χ(u³−du),
which is the asserted negative trace.

The off-diagonal sum is Σ_(g∈H)χ(A), with contribution 1
at g=1. The same indicator and Σ_u χ(u²+d)=−1 give

    b = (1 + Σ_u χ(u⁴−d²))/2
      = (Σ_x χ(x³−d²x))/2.

For the second equality put x=u² with multiplicity 1+χ(x) and
use Σ_x χ(x²−d²)=−1. Substituting x=dz multiplies the character
sum of z³−z by χ(d)=−1, so b=τ_q(1)/2. All quadratic sums here
follow by counting the solutions to v²=u²−c via (u−v)(u+v)=c.

## Consequences for the permanent certificate

For q+1=2ℓ^e the [two-orbit obstruction](PALEY-II.md) now reads

    τ=τ_q(1),  τ≠0 mod ℓ,  τ⁴−8τ²−32=0 mod ℓ.

If τ≡0 the cross-block is zero modulo ℓ and its two separate
blocks certify nonvanishing. Thus only a trace of the fixed curve
E_1 is needed for the decision, with no matrix construction.
In particular q=6961 gives τ=162 and b=81, reproducing the
observed 59-adic blind case, not a zero of the full permanent.

There is also a field restriction: if q=p^f with q+1=2ℓ^e,
then f is a power of two. Otherwise write f=2^s u with odd u>1,
and x=p^(2^s). The factor x+1 of x^u+1 is bigger than 2, so ℓ
divides x+1 and the quotient (x^u+1)/(x+1) is a power of ℓ.
The odd-prime lifting-the-exponent formula makes its valuation
exactly v_ℓ(u), so this quotient is at most u. But x≥3 and
u≥3 imply the quotient is larger than u, a contradiction.
The existing inert-prime nonvanishing criterion covers composite
fields with p≡3 mod 4; the remaining odd characteristic can be
attacked with the fixed-curve trace recurrence.

## Replay (Node)

The two sums are evaluated independently for ten prime fields,
including q=6961. The code checks their exact signs, the torus
half-order, and the sum-of-two-squares identity.

```js
const replay = (q)=>{
const m=x=>((x%q)+q)%q;
const sq=new Set(Array.from({length:q-1},(_,i)=>m((i+1)**2)));
const chi=x=>m(x)===0?0:sq.has(m(x))?1:-1;
let d=2;while(chi(d)!==-1)d++;
const inv=Array(q).fill(0);inv[1]=1;for(let i=2;i<q;i++)inv[i]=m(-Math.floor(q/i)*inv[q%i]);
let a=0,b=1, sD=0,s1=0,L=1;
for(let u=0;u<q;u++){
 const u2=m(u*u), den=m(u2-d);
 if(chi(den)===1){L++;a+=chi(2*u*inv[den]);b+=chi(m(u2+d)*inv[den]);}
 sD+=chi(u*(u2-d));s1+=chi(u*(u2-1));}
 if(2*a!==chi(2)*sD||2*b!==-s1||a*a+b*b!==q||2*L!==q+1)throw Error(`q=${q} failure`);
 const ell=(q+1)/2;
 return {q,d,a,b,sD,s1};
};
for (const q of [5,13,17,37,53,61,73,157,4373,6961]) console.log(replay(q));
```
