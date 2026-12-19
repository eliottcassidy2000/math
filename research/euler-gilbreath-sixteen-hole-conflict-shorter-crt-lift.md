# A shorter lift of the sixteen-hole Gilbreath wheel conflict

The [sixteen-hole mixed construction](shannon-gilbreath-sixteen-hole-mixed-five-tape-conflict.md) remains valid with spread **3,060,983,022,016,810,327,806**, down from 61,361,299,379,831,317,338,598. This reuses the exact same five labeled tapes and same sixteen named holes. The chronological tape order changes; the local tape contents do not.

Retain the original labelled starts modulo the product of the primes through 47 and 131; search small additive multiples of that product, and subtract the smallest resulting start to normalize. The final global translation does not change admissibility. The relative shifts mod 131 remain the same. Exact verification checks every relevant modulus again, because primes not included in the lift can change their verdict.

```js
const T=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const d=["1752571670417229231570","2990954391283521602436","0","3060983022016810327806","1573242049661972291728"].map(BigInt);
const h=[[0,142],[0,150],[1,210],[0,162],[2,150],[1,234],[2,162],[4,200],[1,130],[0,82],[2,58],[2,190],[1,142],[1,150],[4,228],[3,126]];
const A=T.flatMap((t,i)=>t.map(x=>d[i]+BigInt(x)));
const H=h.map(([i,x])=>d[i]+BigInt(x));
const P=Array.from({length:250},(_,i)=>i+2).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true});
const bad=B=>P.filter(p=>new Set(B.map(x=>x%BigInt(p))).size===p);
if(new Set([...A,...H]).size!==251||h.some(([i,x])=>x<=0||x>=T[i].at(-1)||T[i].includes(x)))throw Error("offsets");
if(bad(A).length||String(bad([...A,...H]))!=="131"||H.some((_,i)=>bad([...A,...H.filter((_,j)=>j!==i)]).length))throw Error("not a minimal conflict");

```

The augmented set has 251 elements, so no larger prime can be filled. This is a verified upper bound on witness spread, not proof of minimal spread, and it concerns admissibility rather than occurrence as consecutive primes.
