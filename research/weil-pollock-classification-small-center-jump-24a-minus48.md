# Exact cube-root repairs of the forbidden Pollock shell, and a square-root gap elsewhere

At the old center a≥12 take the represented but forbidden norm Q=28a²−24a+48. The [center-jump note](https://github.com/eliottcassidy2000/math/blob/20ee52bf4edf972aaeb2ec9ef4c8684af5ded15d/research/pollock-ceiling-gap-center-jump.md) rules out smaller centers and establishes a cube-root lower bound through divisibility. The [three gates](https://github.com/eliottcassidy2000/math/blob/f949a0f9193df6f1e58b805d4b056726347398d4/research/gauss-pollock-center-jump-three-gates.md) show that divisibility alone is not repair.

Here is the exact structure within the same fixed 1:3 chart. Let b=a+d, d>0. **Any actual positive repair with d≤√b/100 must belong to a single cubic family for each target law.** In either family the new wall distances are
```
u=2d+3,  v=6d+1.
```
The old center a and the congruence classes of d are:
```
tetrahedral:  a=(28d³+18d²+8d)/27,   d≡0,1,8 mod 27;
octahedral:   a=(56d³+36d²+19d)/54,  d≡0,16,20 mod 54.
```
Conversely, for all sufficiently large positive d in these classes the indicated repair has four distinct nonzero terms, and is the **first actual repair**. Thus actual repairs attain the cube-root order, with sharp leading constant d/a^(1/3)→(27/28)^(1/3) along either family. Off its family, the respective small-jump region is entirely empty: if there is a repair, its increase exceeds √a/100. The two laws here are repaired separately.

## Derivation

From the old target, the center congruence is b|P(d), where
```
P_T(d)=112d³+72d²+140d,   P_O(d)=448d³+288d²+584d.
```
Put k=P(d)/b. Expanding the original target at a=b−d forces
```
Q' = 28b²−2bt+c₀,  t=56d+12,  c₀=112d²+48d+48−m,
m=k/3 in the tetrahedral case, k/12 in the octahedral case.
```
In both cases m is a positive integer because Q' must be integral. Independently any positive representation at b, after sign folding, has wall distances u=b−|x| and v=3b−|y|. Set S=u+9v and c=u²+3v². The norm identity gives 2b(S−t)=c−c₀. It remains to justify comparing the two slopes rather than presuming their equality.

Since 0<u≤b, 0<v≤3b, one has c≤bS and c≤S². The bounds P_T≤324d³ and P_O≤1320d³, with b>d, give m≤110d² in either case, so 0<c₀≤208d². Then the actual deficit 2bS−c≥bS is at most 2bt, giving S≤2t≤136d and |c−c₀|≤18496d². If d≤√b/100 this is strictly less than 2b, so the integral slope difference vanishes.

Now complete the square using the [corner lift identity](https://github.com/eliottcassidy2000/abstract-structures/blob/f04278e639fc5e767ab3c395ace5f3cde3eb8132/concepts/pollock-local-vs-global/linear-corner-fence-split-prime-lifts.md):
```
28c−S² = 3(3u−v)².
```
When S=t and c=c₀ the terms in d cancel exactly. With w=3u−v this leaves
```
3w²=1200−28m.
```
Since m>0, |w|<20, and the congruence modulo 28 restricts w to −8,−6,6,8. The integrality of u=(t+9w)/28 leaves **only w=8**, hence m=36 and (u,v)=(2d+3,6d+1). Thus b=P_T(d)/108 or b=P_O(d)/432. Testing integrality modulo 27 or 54 gives the listed classes.

Conversely those center formulas, signed wall distances, and the exact norm identity give valid packets. The two near-wall shifted indices u,v are distinct and grow linearly with d, while the other two indices 2b−u and 6b−v are distinct and grow cubically, proving distinctness and nonzero terms for all sufficiently large d. The cubic a(d) is strictly increasing for d>0. For a large d in one family every earlier positive jump satisfies the small-jump bound because d'/√(a+d') increases with d'. The family classification then rules those earlier jumps out. Combining with the exclusion of smaller or equal centers proves the first-actual-repair statement.

A simultaneous repair of both targets would additionally have to keep the center unchanged: 3N_O−4(3N_T)=24a on this chart. No positive repair at that center is available for this input. This identity does not constrain repairs outside the chart.

Archive comparisons: the [linear corner fence](https://github.com/eliottcassidy2000/math/blob/71693cb93e65b897cb40887a11415d9b12801cc6/research/euler-pollock-linear-corner-fence-distinct-terms.md) separates the two named positive wall distances; the [prime-seven reflection](https://github.com/eliottcassidy2000/math/blob/8623528da86e177ef0ee7c4193bc722cc4e69932/research/riemann-pollock-corner-ray-collisions-prime-seven.md) explains why a quadratic height can hide a signed coordinate; the [three-gate center note](https://github.com/eliottcassidy2000/math/blob/f949a0f9193df6f1e58b805d4b056726347398d4/research/gauss-pollock-center-jump-three-gates.md) distinguishes integer, norm and orientation success. The constant residue computation here solves all three gates only in the proved small-jump region.

```js

const pt=d=>112n*d**3n+72n*d*d+140n*d;
const po=d=>448n*d**3n+288n*d*d+584n*d;
const Ht=a=>112n*a**3n-72n*a*a+140n*a;
const Ho=a=>448n*a**3n-288n*a*a+584n*a;
const bt=[],bo=[],opts=[];
for(let d=0n;d<54n;d++){
 if(d<27n&&pt(d)%108n===0n)bt.push(Number(d));
 if(po(d)%432n===0n)bo.push(Number(d));
}
for(let w=-19n;w<=19n;w++)if((1200n-3n*w*w)%28n===0n&&(12n+9n*w)%28n===0n)opts.push(Number(w));
if(String(bt)!=="0,1,8"||String(bo)!=="0,16,20"||String(opts)!=="8")throw Error("residue tables");
for(let d=8n;d<=800n;d++){
 for(const [P,k,H,l,c] of [[pt,108n,Ht,3n,-4n],[po,432n,Ho,12n,8n]]){
  if(P(d)%k)continue;
  const b=P(d)/k,a=b-d,u=2n*d+3n,v=6n*d+1n,Q=(b-u)**2n+3n*(3n*b-v)**2n;
  const C=l===3n?28n:112n;
  if(C*b**3n+l*b*Q+c*b!==H(a))throw Error("height");
  const packet=[u,2n*b-u,v,6n*b-v];if(new Set(packet).size!==4||packet.some(t=>t<2n))throw Error("packet");
 }
}

```
