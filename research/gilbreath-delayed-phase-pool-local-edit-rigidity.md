# The 12-site delayed-phase pool is locally irreducible

2026-12-19. On the 32 admissible cap-twelve shapes, [Littlewood's three-common-read construction](https://github.com/eliottcassidy2000/math/blob/84dab627901bf2c4d1e39645f16af9cdc6b97ffb/research/littlewood-cap-twelve-delayed-phase-three-common-reads.md) installs 12 physical sites. It cannot be reduced by deleting one site, **or** by deleting two sites and introducing one new site. At size 12 exactly **44** one-for-one replacements preserve the delay and both read deadlines; **23** of these change the corresponding unordered cut on the shapes (rather than merely moving to a duplicate column).

This is a local minimum: it excludes every size-11 pool overlapping the named pool in at least ten sites, not globally every size-11 pool. A changed cut is a change of the installed register, not necessarily a change in the three-read prefix.

| Retire | Permitted replacement sites |
|---:|:---|
| 12 | 6, 8, 11 |
| 23 | 15, 16, 17, 18, 19, 20, 21, 22, 24, 25, 26 |
| 31 | 30, 32 |
| 52 | 35, 40, 45, 50 |
| 62 | 57, 60, 65 |
| 86 | 78 |
| 90 | 74, 76, 82, 88 |
| 107 | 99, 102, 104 |
| 129 | 112, 114, 119, 124 |
| 132 | 133, 134 |
| 149 | 139, 144, 145, 148 |
| 158 | 152, 153, 156 |

**Method.** Retain the mixed state of the two phase-known halves and the phase-unknown union from the source proof. Search only balanced common splits of both halves; after disclosure require exact balanced split continuation separately for the halves and for their union with relative columns. Duplicate/complementary cuts can share a computation, but the census counts distinct physical sites. Replay starts with the pinned [wheel generator](https://github.com/eliottcassidy2000/math/blob/ec977d6167f6b2eb034eeda5725d57628e0c2471/research/gauss-gilbreath-cap-twelve-raw-window-61-wheel-bound.md), then Littlewood's V and search routines (stop before `const all`; in scripts concatenated with the wheel generator rename the shape array W to avoid collision). Append:

```js
const D=[12,23,31,52,62,90,86,107,129,132,149,158];
let swaps=0,newCuts=0, short=0;
const have=Object.create(null);
for(const i of D){
 const U=D.filter(x=>x!==i);
 if(search(U,3).length)throw Error("one retirement works");
 for(let j=0;j<165;j++)if(!D.includes(j)&&search([...U,j],3).length){
   (have[i]??=[]).push(j); swaps++;
   newCuts+=Number(norm(V[i])!==norm(V[j]));
 }
}
for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++){
 const U=D.filter((_,k)=>k!==i&&k!==j);
 for(let z=0;z<165;z++)if(!D.includes(z)){
   short++;
   if(search([...U,z],3).length)throw Error("two retirements and one addition work");
 }
}
if(swaps!==44||newCuts!==23||short!==10098||
 JSON.stringify(have)!==JSON.stringify({"12":[6,8,11],"23":[15,16,17,18,19,20,21,22,24,25,26],"31":[30,32],"52":[35,40,45,50],"62":[57,60,65],"86":[78],"90":[74,76,82,88],"107":[99,102,104],"129":[112,114,119,124],"132":[133,134],"149":[139,144,145,148],"158":[152,153,156]}))throw Error("bad census");
```

These are offset templates, not 32 realized prime runs. The proof does not lower the unconditional Gilbreath threshold or say anything about Rule 30.
