# The new five- and six-bit witnesses extend to complementary parity scaffolds

The two shortest high-precision witnesses in the [actual-prime census through two billion](https://github.com/eliottcassidy2000/math/blob/8bc8d6c8c9ad4df1463dd7ca8e3461d0276add69/research/weil-gilbreath-five-six-bit-uncapped-through-two-billion.md) have named half-gap windows of the following two forms, with q=2^s.

```
I:  (1,14,16,q+3,4)      and (1,14,q+16,3,4)       s≥5
II: (1,14,6,q+18,3)      and (1,14,q+6,18,3)       s≥6
```

Both templates preserve the full valuation triangle and the distinct first positive drops at depths 2 and 3. But I is admissible only at **odd** precision and II only at **even** precision. Across the two families every s≥5 has a witness to the local admissibility test, without dilation or changing any of the short marks.

## Exact shortest admissible bridges in these two families

Use A and B in the displayed order, or its reverse, and let g be the bridge half-gap. A common boundary prime corresponds to g=0. The exact minima are

| Family, phase | A then B | B then A |
|---|---:|---:|
| I, s≡1 mod 4 | 2 | 2 |
| I, s≡3 mod 4 | 5 | 8 |
| II, s≡4 mod 12 | 5 | 14 |
| II, s≡10 mod 12 | 11 | 11 |
| II, other even s | 2 | 2 |

No other phases are admissible. The total ordinary spans are 4q+152+2g and 4q+168+2g respectively. In particular the two actual record word pairs admit **local** compressed spans of 284 and 428 at their original precisions, far below their observed consecutive-prime pair spans 4,760 and 14,973,002. This does not prove an actual pair at either locally admissible short span.

A positive overlap cannot improve these numbers within either named family. At separations one and two the new first half-gap 1 cannot equal the old second or third. At separation three the shared second entry would require the old last entry to equal 14. At separation four the old last entry would have to equal 1. All fail on either order. At larger separations deleting internal bridge sites preserves span and admissibility while leaving both words unchanged, so the single bridge search is exact for the span objective.

## Fold and wheel certificate

The left edges for I are (1,13,11,q−26,1) and (1,13,q−11,q−22,23); for II they are (1,13,5,q−1,2) and (1,13,q−21,q−25,6). Subtracting adjacent terms gives the same valuation profile in each pair. To verify this as a statement over the entire range, every cell is an affine integer function of q for q≥32 in I or q≥64 in II, and every nonzero constant has absolute value smaller than the corresponding first q. Its valuation is therefore the valuation of its constant unless that constant is zero, in which case it is the valuation of the q term. The replay checks the affine forms themselves, not just numerical agreement on a few rungs.

For the surviving mod-3 phase both individual six-point prefix supports use exactly residues {0,1}. For the other phase both use all three residues, so no choice of bridge can help. At most twelve marked sites remain after collapsing any bridge, so checking 3,5,7,11 is sufficient once the half-offsets are doubled. The exponent period divides 60. The least possible bridge is found by the complete CRT-period scan below.

```js
const mk=(i,q)=>i===0?[[1n,14n,16n,q+3n,4n],[1n,14n,q+16n,3n,4n]]:
 [[1n,14n,6n,q+18n,3n],[1n,14n,q+6n,18n,3n]];
const ps=[3,5,7,11];
const pf=x=>x.reduce((a,v)=>[...a,a.at(-1)+v],[0n]);
const val=x=>x===0n?99:(x<0n?val(-x):(x&-x).toString(2).length-1);
function rows(X,Y){const R=[];while(X.length){R.push(X);const A=[],B=[];
 for(let i=1;i<X.length;i++){
  const dx=X[i]-X[i-1],dy=Y[i]-Y[i-1];if(dx*dy<0n||(!dx&&dy)||(dy-dx)*dx<0n)throw Error("unstable sign");
  A.push(dx<0n?-dx:dx);B.push(dy<0n?-dy:dy);
 } X=A;Y=B;
}return R;}
for(let i=0;i<2;i++){
 const start=5+i, q0=1n<<BigInt(start);
 const R=mk(i,q0).map((w,j)=>{
  const A=rows(w,mk(i,2n*q0)[j]), B=rows(mk(i,2n*q0)[j],mk(i,4n*q0)[j]);
  const left=A.map(r=>r[0]);
  const later=B.map(r=>r[0]), f=2+j;
  for(let t=1;t<=f;t++){const x=left[t]-left[t-1],y=later[t]-later[t-1];if(t<f?(x<0n||y<x):(x>=0n||y>x||left[t]<=0n||later[t]<left[t]))throw Error("drop");}
  return A.flatMap((r,k)=>r.map((x,l)=>{
   const a=(B[k][l]-x)/q0,b=x-q0*a;
   if(B[k][l]-x!==q0*a||b<=-q0||b>=q0)throw Error("affine");
   return b?val(b):a?start+val(a):99;
  }));
 });
 if(R[0].join()!==R[1].join())throw Error("profiles");
 for(let s=start;s<start+60;s++)for(let flip=0;flip<2;flip++){
  const q=1n<<BigInt(s),W=mk(i,q),A=pf(W[flip]),B=pf(W[1-flip]).map(x=>x+A.at(-1));
  function ok(g){return ps.every(p=>new Set([...A,...B.map(x=>x+BigInt(g))].map(x=>x%BigInt(p))).size<p);}
  let g=Array.from({length:1155},(_,i)=>i).find(ok);
  const want=i===0?(s%2===0?undefined:s%4===1?2:flip?8:5):
    (s%2===1?undefined:s%12===4?(flip?14:5):s%12===10?11:2);
  if(g!==want)throw Error([i,s,flip,g,want]);
 }
}
```

The [rootless-wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) separates local residues from gap realization; [prime-ending flow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) warns against equating a good wheel phase and actual prime current; and [phase-marked triangles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) keep the signed fold before its valuation read. Compare the earlier [span-156 named scaffold](https://github.com/eliottcassidy2000/math/blob/109068effeed99a502bbb046c42525af4cba2686/research/gilbreath-actual-156-swap-family-even-precision-obstruction.md), which also has a parity gate but different bridge prices. None of these local results concerns the leading prime-2 wall.
