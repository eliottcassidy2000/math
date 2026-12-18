# Three pinned center charts are necessary and sufficient for uniform local six-slot coverage

This answers the menu question left open in the [single-chart squareclass analysis](https://github.com/eliottcassidy2000/math/blob/74ffa1d794691d9c907e1a71dc279880d7f07813/research/littlewood-pollock-six-slot-pinned-centres-squareclass-gluing.md). One chart need not work for every target, but a menu of **three fixed integral shapes** works at every p≥11, allowing the chart to be selected by the target and the local prime. No menu of two fixed rational shapes does that at all sufficiently large primes. No finite rational menu works for every composite modulus if the *same* chosen chart has to serve the whole modulus.

## The marked failure lines

Use six centered indices a±u,b±v,c±w with a+b+c=0, and tetrahedral polynomial F(x)=(x³−x)/6. Write W=Q/2 for half the prescribed quadratic moment and N for the target sum. Then
```
 u²+v²+w² = W−(a²+b²+c²),
 N = abc + a u² + b v² + c w².
```
For an arbitrary first moment S at p≥11, add h=S/6 to every index. This shifts Q by 6h² and the cubic sum by h times the original Q/2 plus h³−h. The shift is common to all three charts and is invertible on the target data. Hence it suffices to prove the zero-sum case.

Over F_p, the two equations in the three squared offsets specify an affine line. If the centers are distinct modulo p, each squared coordinate has a single root in a line parameter. Two roots coincide only on one of the three failure lines
```
 N = a W + (abc − a(a²+b²+c²))
```
or its b,c analogues. Away from these lines the three roots are distinct. The three-character bound in the [single-chart proof](https://github.com/eliottcassidy2000/math/blob/74ffa1d794691d9c907e1a71dc279880d7f07813/research/littlewood-pollock-six-slot-pinned-centres-squareclass-gluing.md) gives at least (p−15−2√p)/8 points with all three squares nonzero, positive for p≥29. Two nonzero offsets already give a unit Jacobian minor, allowing simultaneous lifting of Q and N.

## An explicit three-chart menu

Use
```
(-11,1,10),   (-8,-2,10),   (-5,1,4).
```
No triple of failure lines, one per chart, can meet over F_p for p≥19: every one of their 27 concurrence determinants is nonzero with prime factors at most 17. All within-chart center differences are units for p≥19 too. Thus for p≥29 some chart is off its three failure lines for each pair (W,N), and lifts. For p=11,13,17,19,23 the replay checks every pair for a representation with a unit minor, ignoring charts whose centers collide. This proves the uniform claim for prime powers as well as for p-adic integers. The constants and offsets are not restricted to a positive integral height window.

## Two charts cannot work at all large primes

Order each rational triple from least to greatest. At either extreme a the two difference coefficients b−a and c−a have the same real sign, so the character of −(b−a)(c−a) is a negative squareclass. For any finite set of extreme-port tests there are infinitely many sufficiently large primes at which all of these characters are negative: choose p≡−1 modulo a common multiple of their quadratic conductors, then apply Dirichlet. At such a prime the binary form
```
 N − [aW+abc−a(a²+b²+c²)] = (b−a)v²+(c−a)w²
```
cannot take any value of p-adic valuation one. Indeed a zero mod p in that form requires both offsets zero mod p.

For two charts choose one extreme each with different slopes, which is always possible as each chart has two different extremes. Their lines meet over Q and therefore mod p away from finitely many primes. Fix W at its intersection residue and choose N above the common intersection residue while avoiding the at most two exceptional lifts mod p² where one of the differences would be zero mod p². Both differences then have valuation one, so neither chart represents that target. This proves the lower bound even though the two charts can switch with the target.

Finally, for any finite rational menu choose a different large anisotropic prime per chart, and prescribe one failing valuation-one target at its prime. The Chinese remainder theorem on (W,N) combines those obstructions modulo the product of the prime squares. This rules out one common chart from the menu on that modulus. It does not obstruct local switching or gluing a *new* shape. This is the same type distinction as the [marked valuation-spread atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/60122467f8ab81c5bf0514157c01e9de1d52b0ac/abstract-concepts/split-prime-valuation-width-of-subset-rotation-banks.md), and as keeping the actual union of marked boundary constraints in the [Petersen simultaneous insertion test](https://github.com/eliottcassidy2000/math/blob/2b7168e4ce9da022d4c8e1083afd55b58372f949/research/petersen-simultaneous-suppression-anchor-peeling-budget.md). This does not prove six-slot integer coverage or five-term Pollock.

## Exact finite replay

```js
const T=[[-11,1,10],[-8,-2,10],[-5,1,4]];
const mod=(x,p)=>(x%p+p)%p;
const mom=t=>t.reduce((s,a)=>s+a*a,0);
const prod=t=>t.reduce((s,a)=>s*a,1);
const L=T.map(t=>t.map(a=>[a,prod(t)-a*mom(t)]));
function smooth(n) {
  n=Math.abs(n);if(!n)return false;
  for(const p of [2,3,5,7,11,13,17])while(n%p===0)n/=p;
  return n===1;
}
for(const t of T)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)
  if(!smooth(t[i]-t[j]))throw Error("difference");
for(const [a,b] of L[0])for(const [c,d] of L[1])for(const [e,f] of L[2])
  if(!smooth((c-a)*(f-b)-(e-a)*(d-b)))throw Error("concurrence");
for(const p of [11,13,17,19,23]){
 const S=[...new Set(Array.from({length:p},(_,i)=>i*i%p))], hit=new Set;
 for(const t of T){
  if(new Set(t.map(a=>mod(a,p))).size!==3)continue;
  for(const u of S)for(const v of S)for(const w of S){
   if([u,v,w].filter(Boolean).length<2)continue;
   hit.add(p*mod(mom(t)+u+v+w,p)+mod(prod(t)+t[0]*u+t[1]*v+t[2]*w,p));
  }
 }
 if(hit.size!==p*p)throw Error([p,hit.size]);
}
```
