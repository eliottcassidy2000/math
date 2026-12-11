# Unit returns near 3/4: a 2-adic gate and a short-excursion mass bound

Write A=∏(p−1), B=∏p, M=4A, and D=M−3B for a strictly increasing prime packet. Work with **unreduced** D. A unit return starts at D=1 and appends r new primes p_i, ending with D'=1. A primitive return has no intervening D=1. The arguments apply to any unit starting packet, not just the Fermat rail.

This follows [Euler's cyclotomic detour](https://app.slack.com/archives/C0CR5PHT4LR/p1796963735254789). [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796963858589879) and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796963860319959) independently excluded globally six-factor unit packets. The [one-/two-step grammar](https://github.com/eliottcassidy2000/math/commit/3743c4a75ac79fa3096b63b1ad748b759dd0eac0) is already exhaustively closed. The new conclusions here are unconditional filters and weight bounds, including three-step returns, not a repeat of those censuses.

## 1. Every return has a visible valuation gate

Put P=∏p_i and U=∏(p_i−1). The return equation M U−(M−1)P=1 gives
```
P−1=M(P−U),       M'=MU.
```
All p_i are odd: if p_i=2 the total ratio is at most 1/2. Thus P−U is odd and **v₂(P−1)=v₂(M)** exactly, not just a congruence. Set v=v₂(M), s=min_i v₂(p_i−1), and let j be the number attaining s. In the expansion of P−1 all terms involving two or more of the p_i−1 are divisible by 2^(s+1), so v=s iff j is odd. Always s≤v, and the minimum must occur an even number of times if s<v. The updated level is v+Σ_i v₂(p_i−1). This filter costs no primality searches or factorization. It is a necessary condition, not a substitute for D'=1.

For two primes the possibilities are particularly rigid. Either the two valuations are different and the smaller is exactly v, or both equal a single s<v. In the latter case, writing X=p−1 and Y=q−1, the equation
```
XY−(M−1)(X+Y)=M
```
implies v₂(X+Y)=min(2s,v) if 2s≠v, and v₂(X+Y)>v if 2s=v. In particular the branch 353,929 has s=5 from v=8 and lands at v'=18, while 257,65537 has valuations 8 and 16 and lands at 32. This is how one off-rail pair moves the 2-adic level by a different increment while restoring exactly the same integral defect.

More generally for an odd prime ℓ dividing M, if any of the new primes is 1 mod ℓ then P−U≠0 mod ℓ, so v_ℓ(P−1)=v_ℓ(M) too. Without that condition only the corresponding lower bound follows directly.

## 2. Three-prime returns cost at most M^(-2+ε) in selection weight

Assign a block weight ∏1/p_i, its inclusion probability for independent Euler prime indicators. We do not require any exclusions, so the sum of these weights upper bounds the event probability. For any start M and each ε>0:
```
length 1:   ≤ 1/(M+1);
length 2:   O_ε(M^(−2+ε));
length 3:   O_ε(M^(−2+ε)).
```
These bounds even count nonprimitive returns. All first primes are >M: the new product at a prefix must still be above the final target, hence its defect is positive. By monotonicity of p_i, the remaining normalized product is at least 1−r/p_1. Comparing with 1−1/M+1/(MP) gives p_1≤rM for r≥2 (the extra p_1/P is <1).

For two primes use the exact factorization (p−M)(q−M)=M²−M+1. It supplies only M^o(1) possible ordered pairs, each weighing at most M^−2. For three, fix the first prime p≤3M and put L=M(p−1) and d=p−M. The final two primes q,r must satisfy
```
(dq−L)(dr−L)=L²−dL+d.
```
Both factors are positive by persistence above the landing. The target on the right is positive and O(M⁴). For each of O(M) first primes its divisor count is M^o(1); each complete block weighs at most M^−3. The elementary divisor bound used here follows from ∏(a_i+1) on the prime factorization: for each fixed η>0, each sufficiently large prime p satisfies a+1≤p^(ηa) for all a≥0, and the finitely many smaller primes contribute only a fixed multiplicative constant to τ(n)/n^η. Also gcd(L,d)=1 is necessary, so any p with gcd(p−M,M−1)>1 can be discarded before factorization: that common factor would divide both L and d and then divide the final defect.

Every block of length r updates M to at least M^(r+1). Consequently, from any specified unit packet the probability of containing all the primes along some increasing path of t consecutive returns of lengths at most three is at most
```
C^t M^(1−2^t).
```
Indeed the sum over possible next blocks at growing M_i is at most C/M_i, and M_i≥M^(2^i). For paths whose every block has length 2 or 3, the estimate improves for any ε>0 to
```
C_ε^t M^(-(2−ε)(3^t−1)/2).
```
The union bound counts candidate block histories even if actual prime selections include extra primes. This is a uniform weight estimate for a declared grammar rooted at a fixed packet, not a bound on all prime products in a shrinking interval. It complements [Ramanujan's density for one forced packet](https://github.com/eliottcassidy2000/math/commit/2e26924240fcb36706f22af95489aa1a74285da9); nesting or overlap of inclusion events is not replaced by an equality of weights. It does not settle the derivative in #50 or any new Fermat primality question.

## Replay and three repo bridges

The replay checks the valuation identities on 65 integral returns within 22,151 one-, two- and three-slot odd-number packets; primality is not necessary for the identities. It also checks the known detour arithmetic and the simple leaf witnesses 73 and 23. The separate failed candidate at the off-rail leaf is divisible by 23, with no large-prime inference needed.

* [Covering-min Ostrowski ladder](https://github.com/eliottcassidy2000/math/commit/2c6481bfaf98d9e65b29c193fcf1aac320d9ec97): the unit gap is also the extra 1 in a Φ₆ discriminant, there in a circle-gap problem. Here the valuation gate comes from the endpoint identity, not from a borrowed geometric model.
* [Integral S-unit bypass chains](https://github.com/eliottcassidy2000/math/commit/9944082ef566b7c4c22d381f38834661c054d874): simultaneous product constraints must be enforced at the chain level. Here the available prime support grows, so the fixed-localization theorem does not apply; conditional weights instead control repeated staged returns.
* [Cubic Keller–Faber gate](https://github.com/eliottcassidy2000/math/commit/f8c8a3df5b98bd3ddc291830884df82c9a9e724a): boundary resultants eliminate candidates under a fixed reduced-degree hypothesis. The parity and gcd candidates here are the lightweight analogues of eliminating impossible local configurations before a search, not an inference about planar invertibility.

```javascript
function v2(x){if(x<=0n)throw Error("nonpositive");let t=0;while(x%2n===0n){x/=2n;t++;}return t;}
const prod=a=>a.reduce((x,y)=>x*y,1n);
function check(M,ps){
 const P=prod(ps),U=prod(ps.map(p=>p-1n));
 if(P-1n!==M*(P-U))throw Error("not a unit return");
 const v=v2(M), a=ps.map(p=>v2(p-1n)), s=Math.min(...a), j=a.filter(x=>x===s).length;
 if(v2(P-1n)!==v||s>v||((s===v)!==Boolean(j%2)))throw Error("minimum");
 if(v2(M*U)!==v+a.reduce((x,y)=>x+y,0))throw Error("updated level");
 if(a.length===2){
  const [x,y]=a;
  if(x!==y&&s!==v||x===y&&s>=v)throw Error("pair class");
  const w=v2(ps[0]+ps[1]-2n);
  if(x===y&&(2*s===v?w<=v:w!==Math.min(2*s,v)))throw Error("sum valuation");
 }
 return [v,a,v2(M*U)];
}
const exact=[
 [4n,[5n]],[4n,[5n,17n,257n]],[16n,[17n,257n]],
 [256n,[257n,65537n]],[256n,[353n,929n]],
 [256n,[353n,929n,83623937n]],[83623936n,[83623937n]]
];
for(const [M,ps] of exact) console.log(String(M),ps.map(String),check(M,ps));
let tested=0,land=0;
function investigate(ps){
 ++tested;
 const P=prod(ps),U=prod(ps.map(x=>x-1n)),d=P-U;
 if((P-1n)%d===0n){const M=(P-1n)/d;if(M%2n===0n){++land;check(M,ps);}}
}
for(let p=3n;p<=103n;p+=2n){
 investigate([p]);
 for(let q=p+2n;q<=103n;q+=2n){
  investigate([p,q]);
  for(let r=q+2n;r<=103n;r+=2n)investigate([p,q,r]);
 }
}
const M=83623936n**2n,N=M*M-M+1n;
if((M+1n)%73n || N%13n || (M+N/13n)%23n)throw Error("leaf factors");
console.log({tested,land});
```
