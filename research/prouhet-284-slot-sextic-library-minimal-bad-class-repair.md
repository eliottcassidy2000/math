# Repairing the 284-slot sixth-moment library without widening it

The [284-slot construction](https://github.com/eliottcassidy2000/math/blob/4b0aafec3d7eb0cbf4a99002799da606e0a5e31c/research/prouhet-284-slot-sextic-library-exact-radix-exception.md) keeps the sixth-moment mark minimum 142 but fails in two residue classes. There is a **universal 156-mark repair in the same 284 shared slots**. If the original two switches must be retained, the extra 14 marks are optimal. This is a width/mark tradeoff, not a global width optimum or a writable-disjoint claim.

## Two bad classes repaired by one dilation

Keep the long parity switch with prime steps (1,23,29,31,43,47,109) and the original 14-mark normalized Gloden switch P. Their divided jumps have gcd 1 except at b≡22 or 51 mod 59, where it equals 59. Add P(z²), also with 14 marks, still preserving moments through order six. Because the trimmed degree of P is 102, its dilation reaches only slot 204 and does not widen the previous slot range 0,…,283.

Write Q=P/(z−1)^7. The third divided jump is Q(b²)(1+b)^7. At either exceptional radix the extra factor 1+b is a unit mod 59, and b² is respectively 12 or 5 mod 59. In both cases b² still has order 29, but neither residue is in the original order-29 common-root pair. Thus Q(b²) is a unit mod 59 by the exact mod-59 gcd with Φ_29. The third switch removes the common prime without changing the behavior at every already good radix. All three switches can be anchored at zero in the shared layout. A repair that retains the original two must add a nonzero switch; Newton's identities force at least seven marks on each side of any such switch, proving marginal optimality.

## General repair lemma: permute roots without creating new ones

Let the parity partner's divided jump be a product of Φ_l at distinct odd prime orders l. For each bad prime p and step order l, with p≠l, let S_(p,l) be the roots of exact order l in F_p at which Q vanishes. Dilation by an integer m coprime to every step order adds the factor [m]_b^7 to Q(b^m). At a root of exact order l this new factor is a unit: b^m≠1 and b−1 is a unit. Thus the bad set for the old and dilated switches together is exactly the part of S_(p,l) whose m-th powers remain in S_(p,l). This gives a precise test for any number of dilations. The case b=1 in characteristic l must be checked separately; dilation coprime to l cannot remove a zero at Q(1).

More explicitly, let a bank comprise the original switch and r dilations. Choose each dilation independently, uniformly in the units at every step order, via CRT. For a fixed (p,l), the size of the remaining common root set has expectation

    |S_(p,l)| (|S_(p,l)|/(l−1))^r,

since multiplication by any given nonzero exponent permutes the l−1 choices. If there are no b=1 obstructions, every bad set is proper, and these expectations sum to less than one, some fixed choice repairs all radices. The list of originally bad (p,l) is finite whenever the resultants are nonzero. This argument repairs a finite list of congruence defects; it says nothing about retaining the same width in arbitrary examples, or about primes in the resulting digit fibers.

## Direct check of the new reads

```js
function Q(A,B){let p=Array(Math.max(...A,...B)+1).fill(0n);for(const a of A)p[a]=1n;for(const b of B)p[b]=-1n;for(let j=0;j<7;j++){let t=p.slice(1);for(let i=t.length-2;i>=0;i--)t[i]=p[i+1]+t[i+1];if(p[0]+t[0])throw Error("powers");p=t}return p}

const A=[0,18,27,58,64,89,101],B=[1,13,38,44,75,84,102];
const q=Q(A,B);
const value=x=>q.reduceRight((s,c)=>(s*x+c)%59n,0n);
if(value(22n)!==0n||value(51n)!==0n||value(12n)===0n||value(5n)===0n)throw Error("mod 59");
const L=[1,23,29,31,43,47,109];let S=[0];
for(const a of L)S=S.concat(S.map(x=>x+a));
if(new Set(S).size!==128||Math.max(...S)!==283||2*Math.max(...A,...B)!==204)throw Error("width");
```
