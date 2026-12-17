# There is no fixed one-cubic repair at 64 phases

At H=32 a [single universal cubic pattern](https://github.com/eliottcassidy2000/math/blob/9908d7563445c9a473a4cca73c5b4c889c9ba524/research/lonely-runner-32-phase-universal-cubic-span-five.md) repairs every sign block throughout the regime. At **H=64**, no such pattern exists, even at the single prime **193**, and even restricting to the single primitive root **11**. For each of the 465 shapes (0,a,b), 1≤a<b≤31, an explicit antiperiodic sign block simultaneously kills its singleton and that cubic. This concerns fixed translate patterns, not three individual readings and not the continuous Lonely Runner bound.

Translation multiplies the evaluation by a unit. Moving a shift by 32 just changes the cubic sign. If two shifts coincide after reduction mod 32, the cubic is a signed translate of the singleton, so it cannot repair its loss. This accounts for every three-shift pattern. The antiperiodic extension is f(j+32)=−f(j). The blocks below certify the zeros directly with no probabilistic assumption. The finder used a deterministic nonzero xorshift traversal; the verifier requires only the retained 127 masks.

## Consequence for physical stride

At p=193 one has v₂(p−1)=6. On any wider dyadic clock with n≥64, label a physical position as i=r+Dj with D=n/64. Use the same obstructing 64-phase word in every slice r. For any fixed pair of strides Da,Db, the [marked Frobenius-slice decomposition](https://github.com/eliottcassidy2000/math/blob/197f105a98dfadfc19f53230827bb54fc681fd38/research/lonely-runner-kleene-frobenius-slice-repair.md) gives zero on every coordinate at the same short root 11. Hence no one **stride pattern**, chosen independently of the short mask, can work at these widths. This lift concerns the stride-restricted patterns; it makes no claim about off-stride pairs on a wider clock. At n=64 there is no such restriction.

Thus the recursive compiler really needs to retain some mask-dependent information beyond the size at the 64-phase rung, unless it is allowed more than one fixed pattern. Kleene self-reference does not supply that missing selection. The result leaves open how many fixed patterns suffice or the sharp adaptive span at 64.

## Standalone witness and verifier

```js
const p=193,z=11, masks=[879596029,4279122296,2324915356,1406486465,2898322483,946273112,2280977059,356009917,148318200,3500266395,2838211950,1123970082,1995743806,387782360,2651366217,2570824285,3151090650,3311411571,1591547654,555762768,3425763404,1737079688,1838180432,1311645590,771746249,4127049309,1618898707,1119958479,1785351197,3371483693,3334655659,4125765371,3625845979,1739473025,2437642548,3510450538,993968400,3193700761,2736192481,61537317,1183342052,3037378763,3240682004,2183939642,3757177879,2058501110,1587999631,567358223,2767689966,94154726,3186863629,3018301355,428129444,683945357,3392667276,1602420671,762748756,3319662280,3962656805,78118347,201775988,3066157751,828044496,3062129004,2868000888,4150833461,331995007,1272472522,1062527153,994897285,4262648351,1397958846,2142470106,1689918619,3381287874,1467853669,682675576,2399699426,3828829579,3423041247,144976487,2148216316,2776324600,1893105582,2620857571,2446447344,410292898,3500474334,1414313565,3116038605,2839684491,2634405423,3443641684,160745424,2036449069,4114759074,3181632268,1865602320,1372579923,302032742,1053095437,2813625536,3391194253,961287067,2061320770,201201960,1185895042,3349341509,968336011,352388544,133290817,1646331477,4047084423,979889629,2750979824,2830806318,2061425634,1030395781,620149301,3195682539,3298477583,199255214,2145534888,3140983049,2506826932,850129838,640837644];
const w=[1];for(let i=1;i<32;i++)w[i]=w[i-1]*z%p;
if(w[31]*z%p!==192)throw Error("root");
const F=(m,i)=>((m>>>(i&31)&1)?1:-1)*(i&32?-1:1);
const V=(m,a,b)=>w.reduce((s,u,i)=>s+u*F(m,i)*F(m,i+a)*F(m,i+b),0)%p;
if(masks.some(m=>V(m,0,0)))throw Error("singleton");
for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)
 if(!masks.some(m=>V(m,a,b)===0))throw Error([a,b]);
```

## Optional deterministic finder

```js
function run(){
 const p=193, pow=(v,k)=>{let x=1;while(k){if(k&1)x=x*v%p;k>>=1;v=v*v%p}return x};
 let z=2;while(pow(z,32)!==192)z++;
 const w=Array.from({length:32},(_,j)=>pow(z,j)),T=w.reduce((x,y)=>x+y);
 const tabs=Array.from({length:4},(_,b)=>{let A=new Uint16Array(256);for(let a=0;a<256;a++)for(let j=0;j<8;j++)if((a>>j)&1)A[a]+=w[8*b+j];return A});
 const ev=m=>((2*(tabs[0][m&255]+tabs[1][m>>>8&255]+tabs[2][m>>>16&255]+tabs[3][m>>>24])-T)%p===0);
 const sh=(x,a)=>a?((x>>>a)|(~x<<(32-a))):x;
 const shapes=[];for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)shapes.push([a,b]);
 let active=shapes,seed=14210155,tries=0,base=0;const seen=[];
 while(active.length&&tries<30000000) {
  tries++;let x=seed;x^=x<<13;x^=x>>>17;x^=x<<5;seed=x;
  if(!ev(x))continue;base++;
  let hit=0;active=active.filter(([a,b])=>{let h=ev(x^sh(x,a)^sh(x,b));if(h)hit++;return !h;});
  if(hit)seen.push(x>>>0);
 }
 for(const [a,b] of shapes)if(!seen.some(m=>ev(m)&&ev(m^sh(m,a)^sh(m,b))))throw Error("uncovered "+a+","+b);
 if(z!==11||shapes.length!==465||tries!==175119||base!==872||seen.length!==127)throw Error("certificate mismatch");
 return {p,z,tries,base,seen,shapes:shapes.length};
}
console.log(run());
```
