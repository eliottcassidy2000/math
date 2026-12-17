# Characteristic 17: fixed cubics across, not just within, the short lanes

The [strided fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md) classifies probes confined to a 16-clock lane. The [marked clock](https://github.com/eliottcassidy2000/abstract-structures/blob/7d42e07d84b9afa21e0462851de0ed603779e952/abstract-concepts/self-reference-versus-named-arithmetic-clock.md) suggests retaining both physical carry and lane identity for the remaining offsets. This note classifies *all* genuine single-cubic probes at the first two sizes beyond 16, in characteristic 17.

For clock N=16h, set m=8h. A sign word is antiperiodic: f(t+m)=−f(t). A pair 0<a<b<m works if the singleton and the cubic g(t)=f(t)f(t+a)f(t+b) never vanish together at a primitive Nth root, for any word. Pair counts use the marked anchor 0, not orbit counts.

| N | Total pairs | Working | Failing |
|---:|---:|---:|---:|
| 16 | 21 | 21 | 0 |
| 32 | 105 | 93 | 12 |
| 64 | 465 | 213 | 252 |

At 32 all 12 failures are exactly the reanchored arithmetic progressions with odd step in Z/16. The example (1,2) has two failing short lanes both encoded by 22 at the base root 3. At 64 that description stops working. The failures consist of 132 triples that can be moved into [0,4] by an invertible affine map of Z/32, plus three further affine orbits represented by (1,10), (1,14), (1,15), together accounting for another 120 pairs. At 64 the genuinely cross-lane pair (1,5) works but (1,14) fails. The working pair (1,5) touches two lanes, not three. All 192 pairs with three distinct residue lanes fail at 64. For the latter, the four lane masks (34,22,22,22) at root 3 produce cubic lane masks (22,34,210,22); all eight are among the 16 zero words for that marked base root.

## Why the finite test is exhaustive

Over F17, if r is any of the eight primitive 16th roots, X^h−r is irreducible for each dyadic h: Frobenius at a primitive 16h-th root has order h by v2(17−1)=4 and repeated squaring. Thus singleton vanishing is *exactly* vanishing on every one of the h short lanes under evaluation at r, giving 16 possibilities per lane, by the [short spectral census](https://github.com/eliottcassidy2000/math/blob/d28fb44b7447d4c3b5b2cdc16be0dc7907d0aa69/research/hardy-lonely-runner-exact-seventeen-thirty-one-spectral-loss.md). For physical offset a, lane i is paired with lane (i+a) mod h, shifted by floor((i+a)/h) short positions. In 8-bit words negative shifts across the antiperiod concatenate the bitwise complement. Taking the product of three signs is the XOR of their three sign masks. The resulting lane has zero cubic evaluation exactly when its word is in the same 16-element set. This includes physically wrapped triples; omitting the carry would give a different census.

Affine transformations of the three addresses only permute sign words, roots, and overall sign or shift factors, so they preserve failure somewhere. For any dyadic h and any 0<a<b≤h, repeat the same singleton-zero short word in every lane. In any lane the three short shifts are drawn from just {0,1}; two coincide and cancel, leaving a singleton translate. This proves the clustered-triple obstruction and every odd-affine image of it, uniformly. In particular the adjacent probe (1,2) works at 16 and fails at **every** larger clock. Each newly classified pattern also lifts by scaling its offsets by N/32 or N/64 respectively, with efficacy and failure both preserved by the strided transfer at its own base length. Thus there are infinitely many instances of a fixed cross-lane probe outside the original 16-clock strided family; (N/64,5N/64) is one.

## Replay

```js
const check=()=>{
const census=(h)=>{
 const m=8*h,ff=new Set();let root=3,checks=0;
 for(let ri=0;ri<8;ri++,root=root*9%17){
 let W=[],P=[],x=1;for(let j=0;j<8;j++,x=x*root%17)P.push(x);
 let good=new Uint8Array(256);for(let s=0;s<256;s++)if(P.reduce((c,w,j)=>c+(s>>j&1?w:-w),0)%17===0){W.push(s);good[s]=1}
 let rot=Array.from({length:9},(_,j)=>W.map(v=>((v|((v^255)<<8))>>j)&255));
 for(let a=1;a<m;a++)for(let b=a+1;b<m;b++) {
  let key=a*m+b;if(ff.has(key))continue;
  let u=[],v=[],a0=[],b0=[];
  for(let r=0;r<h;r++){u.push((r+a)%h);v.push((r+b)%h);a0.push(rot[Math.floor((r+a)/h)]);b0.push(rot[Math.floor((r+b)/h)]);}
  for(let k=0;k<16**h;k++){
   checks++;let yes=true;for(let r=0;r<h;r++){if(!good[W[(k>>(4*r))&15]^a0[r][(k>>(4*u[r]))&15]^b0[r][(k>>(4*v[r]))&15]]){yes=false;break}}
   if(yes){ff.add(key);break}
  }
 }
 }
 const F=[...ff].map(k=>[Math.floor(k/m),k%m]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 const AP=([a,b])=>(b===2*a%m)||(a===2*b%m)||((a+b)%m===0);
 return {h,count:(m-1)*(m-2)/2-F.length,checks,fail:F,nonAP:F.filter(x=>!AP(x)), APbad:F.filter(AP).length};
};
return [2,4].map(census)
};
const [c32,c64]=check();
if(c32.count!==93 || c64.count!==213 || c32.nonAP.length!==0 ||
   c32.checks!==190503 || c64.checks!==111755376) throw Error("census");
function orbit(m,a,b){
 let V=[0,a,b],S=[];
 for(let d=1;d<m;d+=2) for(let q of V)
  S.push(String(V.filter(x=>x!==q).map(x=>((x-q)*d%m+m)%m).sort((v,w)=>v-w)));
 return S.sort()[0];
}
for(const C of [c32,c64]){
 const {h,fail}=C,m=8*h,small=new Set();
 for(let a=1;a<=h;a++)for(let b=a+1;b<=h;b++)small.add(orbit(m,a,b));
 const inside=fail.filter(([a,b])=>small.has(orbit(m,a,b))).length;
 const outside=[...new Set(fail.filter(([a,b])=>!small.has(orbit(m,a,b)))
      .map(([a,b])=>orbit(m,a,b)))].sort();
 if(h===2?(inside!==12 || outside.length!==0):
    (inside!==132 || String(outside)!=="1,10,1,14,1,15"))throw Error("orbit");
}
if(c64.fail.filter(([a,b])=>new Set([0,a%4,b%4]).size===3).length!==192)throw Error("three-lane census");
if(c64.fail.some(([a,b])=>a===1&&b===5))throw Error("mixed probe");
```

This is an exact finite spectral test and an all-length lifting/obstruction law in characteristic 17. It does not establish an all-characteristic fixed cubic or a continuous Lonely Runner bound.
