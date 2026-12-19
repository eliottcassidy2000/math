# Sixteen-hole minimal conflict using five unchanged Gilbreath tapes

The [ten-hole A,A,A,A,C construction](https://github.com/eliottcassidy2000/math/blob/8afe98319e9d0f3a91e3f3859bb16cfbb25451ef/research/shannon-gilbreath-ten-hole-conflict-on-five-fixed-tapes.md) can be enlarged by using existing reflected variants instead of repeating A. The five index lists below are unchanged: A, reflected A, A, reflected C, C in label order. In physical start order they are labels 1,3,4,2,5. The spread is **61,361,299,379,831,317,338,598** (<10^23), a verified upper bound, not a minimality claim.

At prime 131 the five marked blocks have shifts (0,76,26,129,5). Their missing residues are exactly
```
11, 19, 24, 31, 45, 48, 57, 74, 75, 82, 84, 85, 87, 95, 102, 124
```
The sixteen named holes, in that order, fill the missing residues one each. Every prime other than 131 leaves a class even after all sixteen holes are added. At 131 removing any hole reopens its own class. The already existing low-wheel tape structures have not been dilated, altered or retimed internally. As in the ten-hole result, finding an admissible proper set is not a prime occurrence.

The search first sought high coverage of the missing classes by candidate holes at one chosen prime, using local changes in the four relative shifts. It then solved the named-hole assignment, rejecting any selection whose augmented marks in one block were already inadmissible. Finally it aligned safe residues through 53, kept the chosen residue mod 131, and searched small CRT lifts checked through the full finite wheel. The following verification needs none of the search.
```js
const T=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const d=["0","49165966824726255323316","10974417049599365972610","47463883102039511805066","61361299379831317338598"].map(BigInt);
const h=[[0,142],[0,150],[1,210],[0,162],[2,150],[1,234],[2,162],[4,200],[1,130],[0,82],[2,58],[2,190],[1,142],[1,150],[4,228],[3,126]],s=[0,76,26,129,5],miss=[11,19,24,31,45,48,57,74,75,82,84,85,87,95,102,124];
const P=Array.from({length:250},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true});
const A=T.flatMap((b,i)=>b.map(x=>d[i]+BigInt(x))),H=h.map(([i,x])=>d[i]+BigInt(x));
for(const [i,x] of h)if(x<=0||x>=T[i].at(-1)||T[i].includes(x))throw Error("not a hole");
if(new Set([...A,...H]).size!==251||String(d.map(x=>Number(x%131n)))!==String(s))throw Error("input");
const bad=B=>P.filter(p=>new Set(B.map(x=>x%BigInt(p))).size===p);
if(bad(A).length||String(bad([...A,...H]))!=="131"||H.some((_,i)=>bad([...A,...H.filter((_,j)=>j!==i)]).length))throw Error("not minimal");
const classes=new Set(A.map(x=>x%131n));if(String(Array.from({length:131},(_,i)=>i).filter(x=>!classes.has(BigInt(x))))!==String(miss))throw Error("marks");
```
