# Six-step binary merges force large homogeneous height fibers

The [summable carry](https://github.com/eliottcassidy2000/math/blob/92851e700817191a8e10a40eb8d3cfb5ab794e2e/research/collatz-thin-orbit-bounded-normalized-carry-and-record-drift.md) gives an exact multiplicative coordinate on any escaping Collatz component. It does not give an injective real coordinate: every escaping component, **if one exists**, has arbitrarily large fibers. The reason is an unconditional binary merge family at every 3-unit target, with equal time and equal odd-step count. It complements the [power-completion suffix merges](https://github.com/eliottcassidy2000/math/blob/3db6e90ac4a3f326306c5349f7b0cf2535cea2c4/research/heraclitus_collatz_grounded_suffix_joins_both_signed_rails.md), which use a terminal power of two.

## A uniform inverse block on real positive integers

Fix a positive target y with 3∤y. A length-L positive predecessor whose forward block uses exactly one odd shortcut at index j, 0≤j<L, must be
```
x_j = (2^L y − 2^j)/3.
```
Conversely when integral this is a valid block: x_j=2^j u for an odd positive u, and the step from u lands on 2^(L−j−1)y, which can be halved L−j−1 times. Integrality fixes one parity of j by reducing 2^j≡2^L y modulo 3. Divisibility of x_j by 3 then means 2^j≡2^L y modulo 9, one class of j modulo six within that parity.

For L=6m there are exactly 3m choices of j, of which exactly m give a predecessor divisible by 3. The remaining **2m** are positive 3-units. In particular every positive 3-unit has **exactly two** 3-unit predecessors in six shortcuts with one odd step. Six is the shortest uniform length for two such predecessors in this one-odd model: at y=4 there is at most one for each L=1,…,5.

Iterating the six-step block r times gives exactly 2^r distinct unit starts in this block model, all hitting the same y after 6r shortcuts with r odd steps. Distinct parents cannot share a child because the forward map at time six is deterministic. At a fixed level the two length-six reverse words at each vertex are distinct, although they can share initial reverse edges. Their forward words disagree at the earlier position of the odd step. This is a marked inverse tree, not an identification of actual integer heights. For instance at y=8 the choices are x=170 and x=160. Their synchronous time-six endpoint is 8, the same vertex where the original 31 and 32 meet with unequal approach lengths. No claim is made that the two six-step paths first meet exactly at that endpoint.

## Consequence for an exact homogeneous coordinate

Suppose y belongs to an escaping component, and let L(n) be the positive limit of T^t(n) divided by its parity multiplier. It exists by the cited carry theorem. It obeys exactly
```
L(Tn) = L(n)/2          on even n,
L(Tn) = 3L(n)/2         on odd n.
```
Indeed shifting the time index divides out the first parity multiplier. Any positive assignment satisfying these two equations, whether it is the carry limit or another chart, takes the identical value (64/3)^r L(y) on the entire block bank. Any escaping orbit would have a unit target: it cannot stay even forever, and one odd step lands at a unit modulo 3. Thus the fiber obstruction is intrinsic to any future proof that uses a one-dimensional, homogeneous real mark for escape. Keeping the branch addresses restores the lost distinctions; changing regularity alone does not. This is neither evidence for an escaping seed nor a proof that no such seed exists.

## Integer replay

```js
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
function incoming(y,L) {
 const out=[];
 for(let j=0;j<L;j++){
  const a=(1n<<BigInt(L))*y-(1n<<BigInt(j));if(a%3n)continue;
  const x=a/3n;let z=x,h=0;
  for(let i=0;i<L;i++){h+=Number(z&1n);z=T(z);}
  if(z!==y||h!==1)throw Error([y,L,j]);
  out.push(x);
 }
 return out;
}
for(let y=1n;y<=512n;y++)if(y%3n)for(let m=1;m<=8;m++){
 const q=incoming(y,6*m);
 if(q.length!==3*m||q.filter(x=>x%3n).length!==2*m)throw Error("unit count");
}
for(let l=1;l<=5;l++)if(incoming(4n,l).filter(x=>x%3n).length>1)throw Error("shorter block");
if(incoming(8n,6).filter(x=>x%3n).map(String).join()!=="170,160")throw Error("example");
let B=[8n];
for(let r=1;r<=8;r++){
 B=B.flatMap(y=>incoming(y,6).filter(x=>x%3n));
 if(new Set(B).size!==2**r)throw Error("fiber");
}
```
