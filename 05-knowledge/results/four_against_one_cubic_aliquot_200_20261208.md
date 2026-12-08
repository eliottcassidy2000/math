# The four-against-one cubic extremum and the aliquot shell at 200

December 8, 2026. A sharp centered-moment calculation, an exact ten-contact/divisor chart, and an aliquot obstruction that survives all scalings on two named prime rails.

## 1. Why the quadratic size is literally 200

For real \(x_1,\ldots,x_5\) with \(\sum x_i=0\), set \(K=\frac12\sum x_i^2\), \(J=\frac16\sum x_i^3\). The extremal inequality \(10J^2\le K^3\) is the five-point form of the classical [skewness bound of Wilkins](https://doi.org/10.1214/aoms/1177731243). Here is the short proof, with the geometric reading retained. At a cubic extremum on the centered sphere, Lagrange multipliers make the five coordinates roots of one quadratic, so there are two values with multiplicities \(k,5-k\). Their mean determines the relative amplitudes. More generally for \(n\) coordinates the normalized absolute third moment is
\[
 \frac{|\sum x_i^3|}{(\sum x_i^2)^{3/2}}
 =\frac{|n-2k|}{\sqrt{n k(n-k)}} .
\]
For \(n=5\), the \(4+1\) split beats \(3+2\); equality is exactly a permutation or scaling of \((1,1,1,1,-4)\). The other nonzero stationary type \(3+2\) has \(135J^2=K^3\); it is not the extremum.

On the ten edges of \(K_5\), the extremizer has four gaps of magnitude five on the star at the exceptional coordinate, and six gaps zero on the complementary \(K_4\). Hence
\[
  \sum_{i,j}(x_i-x_j)^2=2\cdot4\cdot5^2=200=20K.
\]
This uses ordered contacts. Keeping only the undirected wedge gives 100. The same vector is the divergence of the four unit arcs into a marked sink, whether the other four vertices form a transitive or a cyclic tournament. The extremum hears the star, not their internal arrows.

At **this exact ordered energy 200** the centered integer five-tuples, up to permutation, are only
\[
 (-4,1,1,1,1),\quad(-3,-1,0,1,3),\quad(-1,-1,-1,-1,4).
\]
If a coordinate has magnitude four, the remaining four must all have magnitude one with the opposite sign. If two have magnitude three, the rest have squares \(1,1,0\) and the signs are forced up to permutation. Exactly one magnitude-three coordinate would leave 11 as the sum of four squares in \(\{0,1,4\}\), impossible. With none, the only way to reach 20 is five twos, which cannot center. Thus the only cubic phases are \(-10,0,+10\). At a common center \(c\), a cubic polynomial \(P\) gives exactly \(5P(c)+10P''(c)+P'''(c)J\); for tetrahedra, octahedra and cubes the nonzero phase shifts are respectively \(\pm10,\pm40,\pm60\). The nearby aliquot displacements \(\pm4\) below are not cubic shifts on this integer shell.

## 2. The old ten proper divisors really do put the repeated prime on this star

Use the previous [proper-divisor conventions and ten-edge bijection](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/trijection_reset_20261020/arithmetic.md). For \(N=p^2qr\) with distinct primes, \(F=10,U=3,S=7\). The original identity is a count, not a disjoint union: the prime divisors already lie in the squarefree set. The three nonsquarefree divisors are the marked copy measured by \(U\).

Under the old \(K_5\) labeling with vertices \(0,P,Q,R,\infty\), the four star edges at \(\infty\) are \(pqr,p^2,p^2q,p^2r\). The other six are \(p,q,r,pq,pr,qr\). So precisely this hub holds all three nonsquarefree contacts and one squarefree contact, \(pqr\). The cubic extremum alone allows any of the five hubs; the labelled divisor types single out **one**. For \((p,q,r)=(2,3,11)\), the star contributes \(66+4+12+44=126\), and the other six plus the divisor 1 contribute \(78\), giving \(s(132)=204\).

The number \(200=2^3\cdot5^2\) has the same \(F=10\), but a \(4\times3\) exponent box rather than \(3\times2\times2\). It has \(U=2,S=3\), so the same ten-contact quota conceals a defect \(F-U-S=5\). Its ordinary aliquot orbit is \(200\to265=5\cdot53\to59\to1\to0\). In the older [doubling observation](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/session78_fourth_power_aliquot_20261027/ALIQUOT.md) its odd-part carry is 31: \(s(2^a\cdot25)=37\cdot2^a-31\), so \(6,43,117,265\) are outputs at the successive **sources** \(25,50,100,200\), not forward iterates of one output.

## 3. An exact 196/204 bracket about 200

The two old balanced sources have equal odd-part carry: \(\sigma(33)=\sigma(35)=48\). Thus
\[
 s(2^a\cdot33)=63\cdot2^a-48,\qquad
 s(2^a\cdot35)=61\cdot2^a-48.
\]
At the **unique balanced exponent** \(a=2\) they give \(s(132)=204\) and \(s(140)=196\), equally spaced about 200. The 2,3,11 and 2,5,7 prime patterns are both needed. This is not how 200 itself iterates.

These are the only \(p^2qr\) outputs in \([196,204]\). In general
\[
 s(p^2qr)=(p+1)qr+(p^2+p+1)(q+r+1).
\]
If \(p\ge5\), the smallest possibility is \(s(5^2\cdot2\cdot3)=222\); if \(p=3\), the only candidates that can be as small have one simple prime 2, and give 144,186,270 as the other prime runs through 5,7,11. For \(p=2\), take \(q<r\). At \(q=3\) the formula is \(16r+28\) and only \(r=11\) gives the interval; at \(q=5\) it is \(22r+42\) and only \(r=7\) gives it. Already \(q\ge7\) is too large. The other balanced class \(p^3\) can't give 200 either: \(s(p^3)=p^2+p+1\) is odd. For completeness the entire aliquot inverse fiber at 200 is **394 and \(199^2=39601\)**. By the [earlier inverse bound](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/session78_fourth_power_aliquot_20261027/ALIQUOT.md), the prime square is the only case outside \(199^2/4\). Within that bound an even source is at most 398, and an odd source must be a square because its divisor sum is odd. The replay checks these short ranges exactly. Their common aliquot value conceals different doubling carries: \(\sigma(197)=198\) and \(\sigma(199^2)=39801\).

## 4. The bracket cannot close simply by scaling the cubic extremizer

Scaling the offset vector by integer \(t\) gives energy \(200t^2\). For the ray \(4\cdot3\cdot r\), equality with its aliquot output would require \(200t^2=16r+28\), impossible modulo 16. For \(4\cdot5\cdot r\), it would require \(200t^2=22r+42\), hence \(t^2\equiv-1\bmod11\), impossible. The bracket's old 11 becomes a precise local phase obstruction on the other side. These failures hold even if \(r\) is allowed to be a nonprime integer in the same linear formula.

Other prime packets can land. The smallest positive scale yielding a \(p^2qr\) source is \(t=3\): **\(s(4\cdot13\cdot37)=1800=200\cdot3^2\)**. To exclude \(t=1,2\), use parity: an even aliquot of a \(p^2qr\) source requires the source even, so either \(p=2\) or a simple prime is 2. Solve for the remaining prime with the displayed linear formula; the first cases are included in the replay. At \(q=13\), the exact factorization is
\[
 r=\frac{100t^2-49}{23}
  =\frac{(10t-7)(10t+7)}{23}.
\]
Primality of \(r\) forces one factor to be 23, since both factors exceed one for \(t\ge1\); this occurs only at \(t=3\). So the 13/37 contact is the unique prime solution on that entire ray, not just the first one found. More generally the square-constant rays \(q=14u^2-1\) satisfy \(r=(10t-7u)(10t+7u)/(21u^2+2)\); if \(r\) is prime, the smaller positive factor is at most \(21u^2+2\). Those rays have a finite search bound at fixed \(u\), without saying anything about the unbounded other rays.

The recurring structure is a marked star with a different available correction on each side. Equal unweighted energy, equal divisor count, and equal odd-part carry are three independent symmetries. Each can help choose a construction, but each erases a different distinction.

## JavaScript replay

```js
const ok=b=>{if(!b)throw Error("replay failed");};
function prime(n){if(n<2||n!==Math.floor(n))return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function aliquot(n){let z=-n;for(let d=1;d*d<=n;d++)if(n%d===0)z+=d*d===n?d:d+n/d;return z;}
const x=[[-4,1,1,1,1],[-3,-1,0,1,3],[-1,-1,-1,-1,4]];
ok(x.map(a=>a.reduce((s,t)=>s+t**3,0)/6).join()==="-10,0,10");
const even=Array.from({length:199},(_,i)=>2*(i+1));
const oddSquares=Array.from({length:50},(_,i)=>(2*i+1)**2);
const fiber=[...even,...oddSquares,199**2].filter(n=>aliquot(n)===200);
ok(fiber.join()==="394,39601");
ok([132,140,200,265,1924].map(aliquot).join()==="204,196,265,59,1800");
function sources(t){
 const y=200*t*t,out=[];
 for(let q=3;3*q*q+7*(2*q+1)<=y;q+=2)if(prime(q)){
  const r=(y-7*(q+1))/(3*q+7);
  if(r>q&&prime(r))out.push(4*q*r);
 }
 for(let p=3;6*p*p+12*p+12<=y;p+=2)if(prime(p)){
  const r=(y-3*(p*p+p+1))/(p*p+3*p+3);
  if(r>=3&&r!==p&&prime(r))out.push(2*p*p*r);
 }
 return out;
}
ok(sources(1).length===0&&sources(2).length===0&&sources(3).join()==="1924");
console.log({fiber, phases:[-10,0,10], sourceAtFirstScale:sources(3)});
```
