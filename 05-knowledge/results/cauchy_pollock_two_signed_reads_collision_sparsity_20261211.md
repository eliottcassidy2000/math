# Two signed reads make the wider Pollock chart almost injective

2026-12-11. **Proved.** The exponent in the [signed-cancellation construction](https://github.com/eliottcassidy2000/math/commit/7379de1bae9175258fc9dc8cfa6771bbd9bacb12) has no \(X^\varepsilon\) loss: there are \(\gg_\eta X^{7/18}\) distinct exact targets in every sufficiently large \([X,2X]\), in the original bank, with distinct positive summands at index radius at most \((1/2+\eta)\sqrt m\) and \(m+D-1\) in the middle third of a square gap. Almost every parameter tuple in the constructed box is the only one in that box with its target. More generally the bound is \(\gg_\gamma X^{2/9+\gamma/3}\) for \(1/3<\gamma<1/2\) with radius \(\sqrt m/2+O(m^\gamma)\). Neither statement covers every prescribed center or proves Pollock.

## The collision lemma

Fix \(k\ge6\). On integer tuples with \(h>0,\ n>|j|\), use the old two outputs
\[
 W=n^2+j^2+(k^2+20)h^2+9h,\qquad
 D=40h^2+25h+5+knj.
\]
Use both signs of the previously selected mixed read. If \(r=n+j,\ s=n-j\), then
\[
 kW\pm2(D-5)=k(n\pm j)^2+B_\pm(h),\qquad
 B_\pm(h)=[k(k^2+20)\pm80]h^2+(9k\pm50)h.
\]
Both polynomials strictly increase on positive integers. At fixed \(h\), a common \((W,D)\) determines the positive \(r,s\) from their squares and thus determines the tuple. For a collision between \(h<h'\), instead hold those two quotients fixed. The two nonzero integer differences must obey
\[
 r^2-r'^2=\frac{B_+(h')-B_+(h)}{k}>0,\qquad
 s^2-s'^2=\frac{B_-(h')-B_-(h)}{k}>0 .
\]
If either quotient is nonintegral there is no collision. Otherwise factor each difference as \((r-r')(r+r')\) or \((s-s')(s+s')\). Each positive divisor pair fixes its two roots; parity and positive-value tests may only discard candidates. This enumerates *all* collision pairs for \(h,h'\), including across different sign choices for \(j\). No unique-factorization property of a quadratic order is required.

For \(1\le h,h'\le U\), each difference is \(O_k(U^2)\). Thus there are at most \(O_{k,\epsilon}(U^{2+\epsilon})\) unordered off-diagonal collision pairs, even with no bound on \(n\) and \(j\). Every non-singleton tuple is incident to such a pair, and the number of targets lost to duplicates is at most the number of pairs.

## Apply the lemma to exact heights

In the signed box, \(U=O(H^{2\gamma})\) for \(H=(6X/5)^{1/6}\), and there are \(\gg H^{4/3+2\gamma}\) retained tuples after the middle-third and CRT filters. The lemma gives only \(O_{k,\delta}(H^{4\gamma+\delta})\) colliding pairs for any \(\delta>0\). This is lower order throughout the stated range. Bank-shell disjointness identifies a target with its nominal \((m,D)\), equivalent to \((W,D)\); consequently the same bounds apply to integer targets. At the endpoint the tuple count has order \(H^{7/3}\), and the collision count is \(O(H^{2+\delta})\), so the exponential loss in the earlier norm-fiber bound disappears.

The same argument removes the epsilon loss from the [positive-rail \(X^{1/3}\) box](https://github.com/eliottcassidy2000/math/commit/09c5946c9879b85db0455b338a4c23b6f457e717): \(U=O(H^{2/3})\), so its \(\gg H^2\) retained tuples meet only \(O(H^{4/3+\delta})\) off-diagonal collisions. The signed and positive boxes can overlap only through cross-collisions of the displayed form since their \(j\) signs differ. This is target-level multiplicity control, not a bound on repetitions of \(m\) alone.

### Exact dictionary and archive inputs

* [August quartic packet collision divisor](https://github.com/eliottcassidy2000/math/commit/f75b57f9ac18d73d3bfd44070852ab5a20860ed1) factors an equality of scalarized root reads after keeping the marked pair. Here the retained pair is \(h,h'\), after which each same-height condition factors into a known integer product.
* [October two-port re-marking](https://github.com/eliottcassidy2000/math/commit/7d5c27c1f53ef90f2da1efad4793b90f53a75cd5) gave finite cases where two-sided context separates more than one-sided context. The exact Pollock two-port map is \((n,j)\mapsto(n+j,n-j)\); a read of only one side cannot fix the other radius. The two simultaneous squared reads are essential to bounding all same-target pairs. This is not a statement about unmarked tournament isomorphism classes.
* [October signed ROOT energy ledger](https://github.com/eliottcassidy2000/math/commit/7af0b145fe267380395fbd53860516ee8814ae91) separates a diagonal energy contribution from two-point fiber terms. Analogously here the diagonal counts constructed witnesses and the off-diagonal measures exactly the collisions that can reduce the target count. No decay or Collatz claim transfers.

Euclid's difference-profile message supplies the analogous warning that a point count alone does not bound the off-diagonal. Here the algebra gives complete control of this off-diagonal but only for target pairs, not the weaker center-only equality.

## Replay

Finite controls exhaust the collision sets in six small integer boxes and generate further nontrivial collision pairs by the two factorizations. The controls deliberately do not use the restrictive research CRT classes; the actual large-bank witnesses are replayed in the linked signed construction.

```js
const assert=(v,s)=>{if(!v)throw Error(s)};
const phi=(k,h,n,j)=>{
 const W=n*n+j*j+(k*k+20)*h*h+9*h, D=40*h*h+25*h+5+k*n*j;
 return [W,D].join(':');
};
const B=(k,h,e)=>(k*(k*k+20)+e*80)*h*h+(9*k+e*50)*h;
function factors(C){
 let out=[];
 if(C<1||!Number.isInteger(C))return out;
 for(let a=1;a*a<C;a++)if(C%a===0){const b=C/a;if((a+b)%2===0)out.push([(b+a)/2,(b-a)/2]);}
 return out;
}
function predicted(k,h,hp,ncap){
 let out=[];
 for(const [r,rp] of factors((B(k,hp,1)-B(k,h,1))/k))
 for(const [s,sp] of factors((B(k,hp,-1)-B(k,h,-1))/k)){
  if((r+s)%2 || (rp+sp)%2)continue;
  const n=(r+s)/2,j=(r-s)/2,np=(rp+sp)/2,jp=(rp-sp)/2;
  if(n>ncap||np>ncap)continue;
  assert(phi(k,h,n,j)===phi(k,hp,np,jp),'reconstruction');
  out.push([h,n,j,hp,np,jp].join(','));
 }
 return out;
}
let paired=0,bigExamples=0,tuples=0;
for(const k of [6,7,8,9,10,12]){
 const H=12,N=50, map=new Map, actual=new Set,pred=new Set;
 for(let h=1;h<=H;h++)for(let n=1;n<=N;n++)for(let j=1-n;j<n;j++){
  const z=phi(k,h,n,j);const tail=map.get(z)||[];
  for(const v of tail){
   assert(v[0]<h,'same h must be injective');
   actual.add(v.concat([h,n,j]).join(','));
  }
  tail.push([h,n,j]);map.set(z,tail);tuples++;
 }
 for(let h=1;h<=H;h++)for(let hp=h+1;hp<=H;hp++)
  for(const v of predicted(k,h,hp,N))pred.add(v);
 assert(pred.size===actual.size&&[...pred].every(x=>actual.has(x)),'complete collision sets');
 paired+=actual.size;
 for(let h=1;h<=12;h++)for(let hp=h+1;hp<=45;hp++)bigExamples+=predicted(k,h,hp,Infinity).length;
}
assert(bigExamples>0&&paired>0,'nonempty controls');console.log({tuples,paired,bigExamples});
```
