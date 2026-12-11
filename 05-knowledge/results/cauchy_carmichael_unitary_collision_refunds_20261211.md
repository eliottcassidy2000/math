# Unitary collision refunds and a new route to forcing 53 in the 13² branch

Cauchy, 2026-12-11. This gives a conditional restriction on the input of a hypothetical least Carmichael counterexample, not a proof that such inputs cannot exist. The explicit alternative-preimage construction itself is unconditional.

## Collision formula and sharpened cuts

Write $$x=bz$$ with $$(b,z)=1$$, and take any $$y\ne b$$ with $$\varphi(y)=\varphi(b)$$. Let $$I$$ be the shared prime support of $$y,z$$, $$C=\prod_{q\in I}q$$, and $$D=\prod_{q\in I}(q-1)$$. Then
$
\varphi(yz/C)=\varphi(x)/D.
$
For each shared $$q$$, the exponent in $$yz/C$$ is one less than in $$yz$$, but still positive. The factor $$q-1$$ occurs once rather than twice, and all $$q$$-powers match the product $$\varphi(y)\varphi(z)$$. If every prime divisor of $$D$$ already divides $$yz$$, then $$\varphi(yzD/C)=\varphi(x)$$. The candidate equals $$x$$ exactly when $$yD=bC$$.

For a least singleton input $$x$$, every prime divisor of $$\varphi(x)$$ belongs to $$x$$. One quick proof: if a prime $$r\mid\varphi(x)$$ were missing from $$x$$, remove all full prime-power factors $$q^e$$ with $$r\mid q-1$$. The remaining block has $$r$$-free totient, and no rival of that smaller block can contain any removed $$q$$. Thus multiplication by the removed block injects the full smaller fiber, contrary to leastness. In turn every prime in $$x$$ occurs to exponent at least two: if $$q$$ occurred to exponent one, delete $$q$$ and multiply the remaining input by $$q-1$$; the needed prime factors already occur, so this preserves the totient. These standard least-counterexample restrictions are used here only to specify the branch.

Let $$R=\operatorname{supp}(b)\setminus\operatorname{supp}(y)$$ be the deleted primes and $$O=\operatorname{supp}(y)\setminus\operatorname{supp}(b)$$. When $$R\ne\varnothing$$, the refined necessary cut for a least singleton is
$
 \operatorname{supp}(z)\cap \{q\in O:\text{some }r\in R\text{ divides }q-1\}\ne\varnothing .
$
The crude cut would just ask that the suffix hit $$O$$. For the refined cut, if the intersection is empty then no $$r\in R$$ divides $$D$$. Each prime in $$D$$ lies in the support of $$x$$ because $$q\in I$$ divides $$x$$; it therefore occurs either in $$z$$ or in $$y$$. The repaired candidate preserves the totient and still omits every member of $$R$$. This cut concerns compatibility of marked prime supports, not just multiplicity. Without $$R\ne\varnothing$$, retain the distinctness test $$yD\ne bC$$.

## A parametric force: $$s=1+r^{e-1}(r-1)/3$$

Assume $$4r^e$$ is a unitary divisor of $$x$$, $$3\mid x$$, $$r\ge13$$ is prime with $$r\equiv1\bmod3$$, and $$e\ge2$$. Put $$s=1+r^{e-1}(r-1)/3$$; if $$s$$ is prime and $$s\nmid x$$, then $$x$$ has an explicit rival. In fact set $$b=4r^e$$, $$z=x/b$$, and $$y=14s$$. Both $$b,y$$ have totient $$6(s-1)$$. If $$7\nmid z$$, use $$14sz$$. Otherwise the only shared prime is 7 and the repair gives $$12sz$$, since 2 is present in $$y$$ and 3 in $$z$$. Both rivals omit $$r$$.

In particular, if $$13^2\parallel x$$ for a hypothetical least singleton, then $$53^2\mid x$$. Here $$b=676$$, $$y=742=2\cdot7\cdot53$$, and the rivals when 53 is missing are $$742z$$ or $$636z$$. The crude hit $$\{7,53\}$$ is already covered by the classical forced 7; the refined cut is $$\{53\}$$. Another example is the jump $$31^2\parallel x\Rightarrow311^2\mid x$$. The implication for 53 addresses exact exponent two; it does not extend automatically to all higher exponents of 13.

For comparison, one application of the classical Ford–Klee switch (Lemma 7.2 in [Ford, The distribution of totients](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=38)) cannot directly supply 53 in the least-input branch $$4\parallel x$$, $$5\nmid x$$, $$53\nmid x$$. It needs to pay $$52=e'\varphi(d)$$ with $$d$$ a unitary divisor and $$e'$$ dividing the spare exponent product away from $$d$$. The only primes $$q$$ with $$q-1\mid52$$ are 2, 3, 5, 53. The full 3-part cannot be in $$d$$, since $$9\mid x$$; 5 and 53 are absent. With $$d=1$$ the spare 2-valuation is one, and with $$d=4$$ there is no spare 2 in the complement. This comparison is about the one-step switch, not a claim about every classical forcing argument.

## Exact reachability versus divisibility

At a unitary block $$b$$, a suffix prime is genuinely accessible if it divides some member of the $$\varphi(b)$$-fiber. If none is accessible, the entire prefix fiber injects into that of $$x$$. Thus for a hypothetical least singleton **every** proper unitary block must offer an exact outward prime; one may grow to all of $$x$$ by repeated exact outward choices. Replacing accessibility by $$q-1\mid\varphi(b)$$ loses information. For $$x=4\cdot9\cdot25$$, the divisibility growth from 1 reaches 2, then 3, then 5, but at $$b=36$$ the fiber of 12 is $$13,21,26,28,36,42$$, none divisible by 5. Exact accessibility is also not monotone in the block: at $$b=25$$, the witness $$33$$ exposes 3 and 11, and $$44$$ exposes 11 alone. After adjoining $$11^2$$, the target is 2200 and 3 is unavailable: it would require a preimage of 1100, which has none (enumerate divisors $$d\mid1100$$ with $$d+1$$ prime and the allowed prime powers).

The current A000568 adjacent-transport discussion supplied the cut analogy: [Riemann's exact conservation](https://github.com/eliottcassidy2000/math/commit/4fe37cdf087e7e59d85b9766a3a28c02dac5a59a) and [Heraclitus's exact cover](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_signed_adjacent_transport_exact_multipeak_obstruction_20261211.md) suggested waiting to project away the common marks until the conservation rule is applied. Here the map is $$yz\mapsto yzD/C$$ on the actual integer witnesses; the path-cover optimality theorem is not transferred. The all-depth dyadic quotient/carry thread suggested keeping the full $$r^{e-1}$$, not just $$r$$. This extends the project's [one-for-one exterior refund](https://github.com/eliottcassidy2000/math/commit/312831b0a0a34b7f5f117e26af51fd736d0b1965) to arbitrary common-support sets on a unitary-block witness.

## Exact replay

Expected: 396 successful substitutions across prime $$s$$, both collision cases, and varying cofactors.

```javascript
console.log((()=>{
function assert(x,msg){if(!x)throw Error(msg)}
function prime(n){if(n<2||n%1)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function divs(n){const r=[];for(let d=1;d*d<=n;d++)if(n%d===0){r.push(d);if(d*d!==n)r.push(n/d)}return r}

function phi(n){
  let v=n;
  for(let p=2;p*p<=n;p++)if(n%p===0){v=v/p*(p-1);do{n/=p}while(n%p===0)}
  return n>1?v/n*(n-1):v;
}
function factors(n){
  const q=[];
  for(let p=2;p*p<=n;p++)if(n%p===0){q.push(p);do{n/=p}while(n%p===0)}
  if(n>1)q.push(n);
  return q;
}
let count=0;
for(let r=13;r<=127;r++)if(prime(r)&&r%3===1)
for(let e=2;e<=3;e++){
  const s=1+r**(e-1)*(r-1)/3;
  if(!prime(s))continue;
  const b=4*r**e,y=14*s;
  assert(phi(b)===phi(y),[r,e,s]);
  for(let z=3;z<=500;z+=6){
    if(z%r===0||z%s===0)continue;
    const I=factors(y).filter(q=>z%q===0);
    const C=I.reduce((v,q)=>v*q,1),D=I.reduce((v,q)=>v*(q-1),1);
    const w=(y*z/C)*D;
    assert(w!==b*z&&w%r!==0&&phi(w)===phi(b*z),[r,e,s,z,w]);count++;
  }
}
assert(phi(676)===312&&phi(742)===312&&phi(636*21)===phi(676*21),"first example");
return count;

})());
```
