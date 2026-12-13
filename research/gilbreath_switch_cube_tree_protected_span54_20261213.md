# A fixed-cap switch cube protected by a tree, not a common missed residue

Apply the [switch-bank theorem](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9) to this span-54 two-switch construction:
   
    0,4,{6|10},12,16,22,30,{36|40},46,54.

All four top words have raw gaps at most 10. The two boxes have normalized profiles 1021/1201 and 3243/3423. Both forms of each box give the same complete output after one cut, and the common full first-difference row is 12111121.

The union fills every residue modulo 7, so a test on the union would wrongly reject the bank. The fixed labels mark residues 0,1,2,4,5. The first switch contributes the single edge 6—3, an unmarked tree component. The second switch connects two already marked residues, 1 and 5. Hence every one of the four choices omits a class modulo 7, although no class is omitted by all four. For 2,3,5,11 the union itself misses a class (and any larger prime sees fewer than the 12 union offsets). This explicitly differs from the [earlier span-84 cube](https://github.com/eliottcassidy2000/abstract-structures/commit/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0), whose union is admissible.

```js
const R=[2,3,5,7,11], words=[];
for(const a of [6,10])for(const b of [36,40])
 words.push([0,4,a,12,16,22,30,b,46,54]);
const count=(w,p)=>new Set(w.map(x=>x%p)).size;
const diff=w=>{const g=w.slice(1).map((x,i)=>(x-w[i])/2-1);
 if(g.some(x=>x<0||x>4))throw Error("gap");
 return g.slice(1).map((x,i)=>Math.abs(x-g[i])).join("");};
if(words.some(w=>R.some(p=>count(w,p)===p)||diff(w)!=="12111121"))throw Error("tape");
const union=[...new Set(words.flat())];
if(union.length!==12||R.filter(p=>count(union,p)===p).join()!=="7")throw Error("union");
```
