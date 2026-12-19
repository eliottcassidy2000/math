# A much shorter lift of the same named eight-hole conflict

This is a compression of [Parmenides's eight-hole conflict on A,c,A,C,C](https://github.com/eliottcassidy2000/abstract-structures/blob/c0f2b4034475354217944ea8b6059799352c0d2e/concepts/local-update-global-read/gilbreath-literal-five-block-eight-hole-conflict.md), not a new set of holes. It preserves the five tapes, all eight positions, and their prescribed residues modulo 97.

Pin the old shifts only at primes at most **43**, along with the new shifts modulo **97**. The combined modulus is **1269027849171992910**. The five least CRT representatives are
```
0, 484064515301844846, 222409569333841890, 1216700822804359018, 994295654869749358
```
Add multiples **(0,70,227,486,1706)** of that modulus. The five starts are then
```
0, 89316013957341348546, 288291731331376232460, 617964235520392913278, 2165955806342289653818
```
The last start is under **2.166×10^21**, instead of a lift using the entire wheel through 243. The search selected those multiples by testing the omitted primes, not by preserving their old phases. In particular the final certificate has only 15 pinned prime coordinates, and direct verification of all omitted primes through 241 shows that 97 is still the sole blocker. Modulo 97 the missing mark classes are 20,47,53,65,70,79,85,87, each filled by a different one of the same holes. Any deletion therefore restores admissibility. No claim of minimal spread, actual consecutive primes, or Gilbreath is made.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const T=[0,5,0,2,2], old=[0n,2346030053736n,2626695451380n,4018959046228n,5793662827078n];
const J=[[4,12],[2,282],[2,94],[1,162],[5,200],[4,168],[2,126],[3,162]];
const shifts=[0,56,22,8,64], t=["0","89316013957341348546","288291731331376232460","617964235520392913278","2165955806342289653818"].map(BigInt);
const mod=1269027849171992910n;
const R=["0","484064515301844846","222409569333841890","1216700822804359018","994295654869749358"].map(BigInt), k=[0n,70n,227n,486n,1706n];
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
if(t.some((x,i)=>x!==R[i]+mod*k[i]||Number(x%97n)!==shifts[i]||i&&x-t[i-1]<300n)||
 P.filter(p=>p<=43).some(p=>t.some((x,i)=>(x-old[i])%BigInt(p))))throw Error("clamp");
const M=T.flatMap((j,i)=>X[j].map(x=>t[i]+BigInt(x)));
const H=J.map(([i,x])=>{if(x<=0||x>=X[T[i-1]].at(-1)||X[T[i-1]].includes(x))throw Error("hole");return t[i-1]+BigInt(x);});
const bad=z=>P.filter(p=>new Set(z.map(x=>x%BigInt(p))).size===p);
if(bad(M.concat(H)).join()!=="97"||H.some((_,i)=>bad(M.concat(H.filter((_,j)=>j!==i))).length))throw Error("not minimal");
```
