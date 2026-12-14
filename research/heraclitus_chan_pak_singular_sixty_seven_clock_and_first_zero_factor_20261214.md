# The singular 67-clock of the physical Hamilton-count cube

The [ordinary affine Hamilton cube](https://github.com/eliottcassidy2000/math/blob/91cc64d4cfa55eb6f7f28126a20bf2569ea63926/research/chanpak_physical_affine_cube_prime_power_trade_20261214.md) has actual strong tournaments and ordinary path-count increments. The [13-clock formula](https://github.com/eliottcassidy2000/abstract-structures/blob/91671f7ac0c897669ab66af77e239bd0646b9a65/cards/marked-ray-escape/chanpak-physical-cube-thirteen-clock.md) writes a nonterminal mark with n=k−i as 15^(k−2)*(1096+1785*(72/5)^n)/67. At 67 neither testing the numerator modulo 67 nor treating the denominator as a unit works. The underlying sum gives a unique lift, not a globally invisible clock.

## The singular lift

Put R=72/5=1+67/5. Remove the 67-unit 15^(k−2), leaving
```
F(n)=43+357*(1+R+...+R^(n−1)).
```
Modulo 67 this is 43+22n, with its unique zero at n=62. For h≥0,
```
F(n+67^h)−F(n) = 357 R^n (R^(67^h)−1)/(R−1) ≡ 357*67^h mod 67^(h+1).
```
Indeed if U≡1 mod 67 then (1+U+...+U^66)/67≡1 mod 67 by binomial expansion (67 is odd); multiply this for U=R^(67^i). The increment has exact valuation h and unit 22. Consequently a lift from v to v+a*67^h has one allowed next digit a modulo 67. If n_b is the least positive lift, it is the only root class modulo 67^b; in particular n_b is never the zero class. The terminal mark 2*15^(k−1) is always a unit.

The first forest of zero factors therefore begins at k=n_b+1. The first four minima on the pure clocks 67, 67², 67³, 67⁴ are **63, 3547, 43948, 11172179** blocks.

## Why accumulated content never beats the zero factor

This also settles the higher 13-power question. For either p=13 or p=67, write the period of the unique nonterminal root class at level j as t*p^(j−1), with t=6 or t=67, respectively. The root classes nest. At level b let u=p^(b−1) and phi=(p−1)u. Before the first factor disappears, k≤n_b, and the [prime-power charge sum](https://github.com/eliottcassidy2000/math/blob/873663a9e990e2786a8f242c447d224f25cedd0d/research/gilbreath_cyclic_apex_trade_all_prime_power_digits_and_support_20261214.md) is
```
S(k)=k+sum_(1≤j<b)(p^j−p^(j−1)) J_j(k),
J_j(k)= #{1≤n<k : n≡n_b mod (t*p^(j−1))}.
```
It is nondecreasing in k. At k=n_b, J_j=floor((n_b−1)/(t*p^(j−1)))≤p^(b−j)−1. Also n_b≤t*u−1 in both cases (the base root is nonzero). Hence
```
S(k) ≤ (t−1+(b−1)(p−1))*u ≤ b*phi.
```
The exact common p-content exponent before a zero factor is max(0,floor((S−u)/phi)). It is at most b−1, so the full signed histogram never vanishes modulo p^b before the first physical factor does. Thus k=n_b+1 is the exact first disappearance for *every* 13-power and 67-power. This proof does not apply to an arbitrary mixed clock, where other components of the same factor can survive, and does not remove the ordinary path count's 3-divisor restriction.

## Exact replay

```js
const p=67n;
const mod=(x,q)=>(x%q+q)%q;
function pow(x,n,q){let r=1n;for(;n;n>>=1n,x=x*x%q)if(n&1n)r=r*x%q;return r}
function inv(x,q){let a=mod(x,q),b=q,s=1n,t=0n;while(b){let k=a/b;[a,b]=[b,a-k*b];[s,t]=[t,s-k*t]}if(a!==1n)throw Error('not a unit');return mod(s,q)}
function F(n,q){const Q=p*q,R=mod(72n*inv(5n,Q),Q),z=pow(R,n,Q)-1n;if(z%p)throw Error('pre-division');return mod(43n+1785n*(z/p),q)}
let n=0n,P=1n;
for(const goal of [62n,3546n,43947n,11172178n,514950203n,39668578306n,2301128132531n]){
 const q=P*p,options=[];
 for(let a=0n;a<p;a++)if(F(n+a*P,q)===0n)options.push(n+a*P);
 if(options.length!==1||options[0]!==goal)throw Error('lift');
 n=options[0];P=q;console.log(String(n+1n));
}

```
