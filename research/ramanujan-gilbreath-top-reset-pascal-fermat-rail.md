# Closed form for the upper Gilbreath reset rail

The [upper reset closure](https://github.com/eliottcassidy2000/math/blob/059807f2f77cfa5403a717cae4fd64f169858f2b/research/gilbreath-upper-reset-append-pascal-slack-dynamics.md) appends q=S+1, where S is the sum of the old right edge. This note solves the iteration for the **source endpoints**. From the initial prime pair (2,3), this rule produces the Fermat candidates at the power-of-two exponent positions, interspersed by forced composite terms. In fact, **no** such rail starting at a prime endpoint stays prime indefinitely.

Let c_0=p be the current endpoint, c_m=1 the wall height, and c_1,…,c_(m−1) the even entries of the right edge. Write L=m−1 and z_j=c_(m−j)/2 for 1≤j≤L. The complete reset condition is z_j≤1+Σ_(ell<j)z_ell. At q=S+1 all edge steps use the subtraction branch. Reversing and scaling the new edge gives
```
z'_j = 1 + Σ_(ell<j) z_ell    (1≤j≤L+1),
q−p = 2(1 + Σ z_j).
```
The new list is complete because z'_j≥z_j on the overlap. Now mark the **deficits from the full doubling edge**, e_j=2^(j−1)−z_j. These are nonnegative in the complete model and transform by the exclusive Pascal sum e'_j=Σ_(ell<j)e_ell. At iteration t≥1 their exact formula is
```
e^(t)_j = Σ_(ell≤j−t) C(j−ell−1,t−1) e_ell.
```
Summing these formulas over the moving edge, then over the successive appends, gives
```
p_t = p_0 + 2^(L+1)(2^t−1) − 2 Σ_(ell=1)^L e_ell C(L+t−ell,t−1)  (t≥1).
```
Indeed Σ_j e^(t)_j=Σ_ell e_ell C(L+t−ell,t), including t=0; one further hockey-stick sum yields the endpoint formula. The binomial correction is polynomial in t because the lower index can be written L−ell+1.

## Prime sites and forced composites

Starting at (2,3) gives L=0 and the exact source tape
```
2,3,5,9,17,33,65,129,257, …
```
with wall height one at every step. Apart from the initial 2, the sites are 2^n+1 for n≥1. If n has an odd divisor greater than one, the sum-of-odd-powers identity factors the site. The only possible prime sites are therefore the Fermat exponents n=2^k. This is a literal Gilbreath–Pascal construction of the candidates, not a proof of the number of Fermat primes. In particular the rail already uses 9 where consecutive primes use 7.

For an arbitrary complete seed ending at a prime p_0, choose a with p_0^a>L+1. For positive t divisible by (p_0−1)p_0^a, Fermat's little theorem makes 2^t−1 vanish mod p_0. In the binomial term, rewrite the lower index as L−ell+1. The bottom a base-p_0 digits of the upper index are exactly L−ell. Lucas then gives zero mod p_0 because a larger lower index cannot be digitwise bounded by that block. Thus p_t is divisible by p_0 for all these t. The rail is strictly increasing, so these are infinitely many forced composite sites. This conclusion is arithmetic at a specified endpoint, not a prediction about lengths of prime gaps.

For a nearby finite example, (2,3,5,7,11,17,29,31) gives S=54 with a complete edge. Appending the prime 53=S−1 still gives height one but breaks completeness. The largest new bad endpoint is 111, at height three. The genuine next prime 59 already lands at height three in this **skipping-prefix** case; for the earlier earliest-frontier barrier see [the independent two-append census](https://github.com/eliottcassidy2000/math/blob/f37f1c3537fbbcb922f7d6341fa9c7984ce0ab6f/research/gilbreath-terminal-reset-not-closed-under-two-consecutive-prime-appends.md). The invariant for the maximal branch cannot simply be used for genuine primes. Cross-reference the [curried Pascal horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) for the backward use of the same triangle.

## Replay

```js
const E=a=>{const c=[];for(let b=a;b.length;b=b.slice(1).map((x,i)=>Math.abs(x-b[i])))c.push(b.at(-1));return c;};
const add=(c,q)=>{const a=[q];for(const x of c)a.push(Math.abs(a.at(-1)-x));return a;};
const sum=a=>a.reduce((u,v)=>u+v,0);
const ok=c=>{if(c.at(-1)!==1)return false;let s=2;for(let j=c.length-2;j>0;j--){if(c[j]>s)return false;s+=c[j];}return true;};
function C(n,k){if(k<0||n<k)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;}
function check(c){
 const p=c[0],z=c.slice(1,-1).reverse().map(x=>x/2),L=z.length,e=z.map((x,j)=>2**j-x);
 for(let t=1;t<=8;t++){
  c=add(c,sum(c)+1);
  const now=p+2**(L+1)*(2**t-1)-2*e.reduce((u,v,j)=>u+v*C(L+t-j-1,t-1),0);
  if(c[0]!==now||!ok(c))throw Error("top rail");
 }
}
for(const a of [[2,3],[2,3,5,7],[2,3,5,7,11,17,29,31]])check(E(a));
const p=E([2,3,5,7,11,17,29,31]),b=add(p,53);
if(String(p)!=="31,2,10,4,0,4,2,1"||!ok(p)||sum(p)!==54||
 String(b)!=="53,22,20,10,6,6,2,0,1"||ok(b)||
 add(b,59).at(-1)!==3||add(b,111).at(-1)!==3||
 [113,115,117,119,121].some(x=>add(b,x).at(-1)!==1))throw Error("two-unit example");
```
