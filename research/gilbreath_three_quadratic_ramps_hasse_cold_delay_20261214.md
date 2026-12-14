# Three quadratic ramps: Hasse buys a cold delay of 3B/2−84

Build on [Euclid’s triangular ramp](https://github.com/eliottcassidy2000/math/blob/68ece150f570d6ce11359801e8a5179119af23f2/research/gilbreath_quadratic_cold_prefix_linear_cap_20261214.md) and [Heraclitus’s reversed ramp](https://github.com/eliottcassidy2000/math/blob/02c902f3f94fd06c05511908d89b51217b389d9d/research/heraclitus_gilbreath_quadratic_mountain_cold_delay_near_unit_slope_20261214.md). The admissible cold delay before the first hot half-height 4 is at least **3B/2−84 for every even gap cap B≥90**. On 48,384 of the 255,255 cap-parameter residue classes the explicit three-ramp construction reaches **3B/2−3** with no slack. This is a wheel-admissibility theorem, not an occurrence result on consecutive primes. The large-prime input is [Hasse’s elliptic-curve bound](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/), not an independence heuristic for the three images.

## Word, exact small wheel, and bound

Let h≥17. Use the following half-gaps in order:
    1,2,…,h+1 ; h,h−1,…,1 ; 2,3,…,h+1 ; h−3.
The first 3h successive absolute differences of half-gaps are 1. The last is 4. The full gap cap is 2h+2. The cold part has two turns; there can be at most 3(B/2−1) cold comparisons in any half-gap walk with two turns and unit steps, so this word reaches the two-turn geometric bound.

Let P=2h(h+2). The label offsets before the last are in three explicit quadratic images:
    Q_1(n)=n(n+1)
    Q_2(n)=P−n(n+3)
    Q_3(n)=P+n(n+1).
Indeed P is the sum of the first full gaps up and nearly down (ending at half-gap 2) and the subsequent gap 2 gives P+2, which occurs at n=−1 in Q_2 and n=1 in Q_3. The final offset is F=P+(h+1)(h+2)+2h−6. For any odd prime p≤h, each of the three pieces already traces the full corresponding image modulo p; at larger p it suffices to use the union of the full images as an upper bound on occupied classes.

The exact admissible h-residues at small primes are described by excluding the following:
    p=3: 2
    p=5: 4
    p=7: 1,4,6
    p=11: 2,10
    p=13: 9
    p=17: 2,6,9.
At 19,23,29,31, all residues of h pass even on the full images. At 2 all offsets are even. The small wheel has period 255255, exactly 48384 allowed residues, and the longest stretch of forbidden residues is 27, with 11 such stretches per period. Therefore if B≥90 is even choose h in [B/2−1−27,B/2−1] in the small wheel. Then h≥17 and 3h≥3B/2−84.

## Why three quadratic images do not fill any large wheel

Modulo p>31, complete the squares. The images have centers A=−1/4, C=P−1/4, B'=P+9/4, with square signs +,+,− respectively. A hole x must satisfy
    χ(x−A)=χ(x−C)=χ(B'−x)=−1.
If two centers coincide with conflicting demands when p≡3 mod 4, the two images by themselves would cover the wheel. That cannot occur: B'−C=5/2 and B'−A=(4(h+1)^2+1)/2, both nonzero at such p>31. For p≡1 mod 4 any coincident demands agree. If centers coincide, discard duplicate constraints.

For distinct centers, expand the sum over x of the product of the three factors 1−χ, divided by 8. First moments vanish; the three two-factor moments each have magnitude 1 (count the hyperbola (u−v)(u+v)=d to get the elementary quadratic character sum). The cubic term has magnitude ≤2√p from the elliptic curve y²=(x−A)(x−C)(B'−x), with three distinct roots. The weight may overcount at each of the three centers by at most 1/2. Therefore the number of holes before the final offset is at least (p−15−2√p)/8>1 for p≥37. With only two distinct compatible demands the analogous lower bound is (p−5)/4>1; with one there are (p−1)/2 holes. So the final offset never closes the last hole. This is the actual gain from the elliptic bound: it allows a third ramp without a growing primorial. A fourth ramp needs new arithmetic, since new center differences need not be norms of the form 4t²+1.

For any selected h, Dickson’s conjecture would realize this exact finite word on consecutive primes: use separate primes larger than its span to force each unselected interior position composite by CRT, then apply Dickson in the resulting progression. This conditional statement does not address the wall from prime 2.

## Three independent archive draws

- [Catalan marked-root cubic cover](https://github.com/eliottcassidy2000/math/commit/93a1dc2babdb6fca5627142eaf81e9b3d59088c3): distinguish the cubic from its marked ramification geometry. Here the three quadratic centers explicitly distinguish elliptic and collapsed charts.
- [Paley/Siegel moment checkpoint](https://github.com/eliottcassidy2000/math/commit/1ba9d104df6ab893a948441fca3de1ca6695c202): separate character products by the number of participating factors. The cubic, not any individual quadratic image, is the new term.
- [Collatz ternary-controller integer audit](https://github.com/eliottcassidy2000/math/commit/5993cfa0d40a4e9c6e2479c25c6eff83aebb04da): terminating a specified controller and descending are different properties. Here admissible label geometry and actual consecutive-prime realization likewise have different certificates.

## Replay

```js
const ps=[3,5,7,11,13,17,19,23,29,31], m=(a,p)=>(a%p+p)%p;
function good(p,h){
 const P=2*h*(h+2),T=new Set([m(P+(h+1)*(h+2)+2*h-6,p)]);
 for(let n=0;n<p;n++){T.add(m(n*(n+1),p));T.add(m(P-n*(n+3),p));T.add(m(P+n*(n+1),p));}
 return T.size<p;
}
const A=ps.map(p=>Array.from({length:p},(_,h)=>good(p,h)));
const expected=[[2],[4],[1,4,6],[2,10],[9],[2,6,9],[],[],[],[]];
if(JSON.stringify(A.map(a=>a.flatMap((b,i)=>b?[]:[i])))!==JSON.stringify(expected))throw Error("small wheel");
const M=255255, pass=h=>A.slice(0,6).every((a,i)=>a[h%ps[i]]);
let count=0,best=0,run=0,at=0;
for(let h=0;h<2*M;h++){
 if(h<M&&pass(h))count++;
 run=pass(h)?0:run+1;best=Math.max(best,run);
 if(run===27&&h<M)at++;
}
if(count!==48384||best!==27||at!==11)throw Error("CRT wheel");
for(let h=17;h<500;h++){
 const d=[...Array.from({length:h+1},(_,i)=>2*(i+1)),...Array.from({length:h},(_,i)=>2*(h-i)),...Array.from({length:h},(_,i)=>2*(i+2)),2*h-6];
 if(d.length!==3*h+2||Math.max(...d)!==2*h+2||
 d.slice(1,-1).some((g,i)=>Math.abs(g-d[i])!==2)||Math.abs(d.at(-1)-d.at(-2))!==8)throw Error("word");
 const H=[0];for(const g of d)H.push(H.at(-1)+g);
 let prime=[],ok=true;for(let p=2;p<=H.length;p++){
  if(prime.some(q=>q*q<=p&&p%q===0))continue;prime.push(p);
  if(new Set(H.map(g=>g%p)).size===p){ok=false;break;}
 }
 if(ok!==pass(h))throw Error("direct all-prime replay");
}
console.log({period:M,count,best,at,checkedExactWords:483});
```
