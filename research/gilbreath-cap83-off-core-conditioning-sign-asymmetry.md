# Which off-core conditioning preserves negative association?

The [conditional competing-urn interpretation of the 25-site core](https://github.com/eliottcassidy2000/abstract-structures/blob/28fbce536d7f4849db0a992476329978289e9f62/abstract-concepts/gilbreath-cap83-conditional-urn-core-and-convex-order.md) allows reads at retained sites. It has a one-sided extension to excluded sites. **Arbitrarily many off-core negative reports (“this site is still uncleared”) preserve the conditional law needed for the core bound. A single off-core positive report can destroy negative association.** The failure occurs in the actual leading cap-83 row through prime 97.

## Negative off-core reports are primewise filters

For fixed off-core sites X, “none in X has cleared” is the intersection over primes of “the chosen start class avoids the legal deletion buckets of X.” Since the prime choices were independent, conditioning on that positive-probability event leaves them independent, uniformly restricted at each prime. On the core, each allowed class still clears at most one site; it might now have zero probability of clearing a particular site. Thus the core still has a competing-urn law. [Chan's conditional negative-association theorem](https://arxiv.org/html/2509.06273v1) now applies to further core occupancy or exact-hit-count reads in their respective protocols. An adaptive transcript poses no additional issue: once its answers are fixed, it is just the conjunction of the displayed conditions. Interleaving core queries with off-core negative reports gives exactly the same conditioning event. At the new conditional marginals the core's clearance is bounded by their product and the matched binomial as before.

## One positive off-core read gives a literal counterexample

Use just the secondary primes 89 and 97. Take the excluded half-offset x=20 and retained y=117,z=159. At 89 the three sites have distinct legal residues. At 97, x and y share a legal residue, while z is endpoint-protected (159≡62 mod 97). The exact allowed counts are 78 and 86. Condition on x having cleared and write S_y,S_z for the survivor indicators of the retained sites. Then
```
P(x cleared) = (78+86−1)/(78·86) = 163/6708.
E(S_y | x cleared) = 85/163.
E(S_z | x cleared) = 162/163.
E(S_y S_z | x cleared) = 85/163.
Cov(S_y,S_z | x cleared) = 85/163² > 0.
```
Indeed if y survives then 97 did not hit the shared bucket, so 89 must have hit x to clear it. This forces z to survive, because its only available hit was a different 89 bucket. Conversely z fails to survive while x clears only when 89 hits z and 97 hits the shared bucket; there is exactly one such pair of class choices.

Therefore one positive report outside the core can invalidate the negative-association argument and the product-of-conditional-marginals clearance bound. The conditional marginals in this example are sufficiently unequal that it does **not** reverse the coarser same-mean binomial bound; it does not settle whether an off-core positive read can reverse that bound in the full cap-83 row.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335],x=20,y=117,z=159;
const H=p=>new Set(E.map(e=>e%p));
let n=0,Y=0,Z=0,YZ=0;
for(let a=0;a<89;a++)if(!H(89).has(a))for(let b=0;b<97;b++)if(!H(97).has(b)){
 const S=q=>q%89!==a && q%97!==b;
 if(S(x))continue;
 n++;Y+=S(y);Z+=S(z);YZ+=S(y)&&S(z);
}
if([n,Y,Z,YZ].join()!=="163,85,162,85")throw Error("conditioning");
console.log({n,Y,Z,YZ,covNumerator:n*YZ-Y*Z});
```

The read is a named CRT clearance flag, not a notification that an integer endpoint is prime.
