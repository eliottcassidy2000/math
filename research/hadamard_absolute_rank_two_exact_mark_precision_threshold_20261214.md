# Exact rank-two threshold at every marked local precision

The [projective evaluation height test](https://github.com/eliottcassidy2000/math/commit/ae5989cd697fb384aa3964dd33c45e76404275c1) has a sharper result when two sections remain. Let g divide D and demand that the compared evaluation point t agree with 0 modulo g in the fixed frame. Use degree at most one and sup coefficient height. Then

    max_{t=0 mod g} min{|(a,b)|_infty : (a,b) != 0, a+tb=0 mod D}
       = min{H>=0 : (floor(H/g)+1)(H+1) > D/g}.

This is an exact information-versus-height law for a single checked local chart, not a Diophantine height bound for rational points. Taking D=l^K and g=l^e makes the mark a genuine precision condition.

Indeed write a=g u and t=g s, so u+s b=0 mod D/g. If the box on the right has too many lattice points, pigeonhole on 0<=u<=floor(H/g), 0<=b<=H and subtract. This proves the inequality for every s. Conversely, for the largest H where the box count is at most D/g, choose s=floor(H/g)+1. In the symmetric box with |u|<=s−1 and |b|<=H, a nonzero pair cannot give the integer zero since s>|u| if b is nonzero, and also |u+s b|<s(H+1)<=D/g. Therefore no nonzero section is present through that height, attaining the pigeonhole threshold. In the deep-mark range g>=sqrt(D), the answer simplifies exactly to D/g. For shallower marks the square-root determinant scale persists up to a fixed factor (and g=1 gives floor(sqrt D) exactly). The phase-dependent floor keeps the transition from being a smooth extrapolation.

Replay (Node.js) exhausts every allowed mark and section box for 1<=D<=90, all divisors g of D:
```js
const assert=require('node:assert/strict');
let cases=0;
for(let D=1;D<=90;D++)for(let g=1;g<=D;g++)if(D%g===0){
 let h=0;
 while((Math.floor(h/g)+1)*(h+1)<=D/g)h++;
 let best=0;
 for(let t=0;t<D;t+=g){
  let min=Infinity;
  for(let b=-h;b<=h;b++){
   const r=((-t*b)%D+D)%D;
   const a=b===0?D:Math.min(r,D-r);
   min=Math.min(min,Math.max(a,Math.abs(b)));
  }
  best=Math.max(best,min);
 }
 assert.equal(best,h);cases++;
}
console.log(cases);
```
