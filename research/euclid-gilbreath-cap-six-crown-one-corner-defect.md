# One corner defect repairs the cap-six crown at 23

Continue the [fully additive guard bound](https://github.com/eliottcassidy2000/math/blob/4982af903a9fd85ff0730580378ead53e30dd660/research/euclid-gilbreath-cap-six-crown-additive-guard-ceiling.md), with old phase fixed at 271 modulo 2310. All optimal 43-of-45 additive solutions miss **the same sites**: offsets 10 and 36 at prefix 3, suffix 2. Both are 10 mod 13. One nonadditive phase entry at this corner, changing the phase mod 13 from 1 to 3, guards both. It does not unguard offset 12, already covered by 17. All 99 retained forms stay prime-eligible.

| Guard | Three row shifts | Three column shifts |
|---|---|---|
| 13 | 0,9,6 | 8,8,8 |
| 17 | 0,0,0 | 9,5,9 |
| 19 | 0,0,2 | 7,2,7 |
| 23 | 0,0,0 | 6,16,10 |

Add 2 only at row 3, column 2, modulo 13. This is one genuinely nonadditive entry: a rectangle containing it has nonzero alternating phase sum. Zero edits cannot suffice; one does. Ceiling 23 is sharp even if independent corner phases are allowed, since through 19 the top-left corner can cover at most 4 of its 5 holes.

For uniqueness, a 43-site mask needs at least 25 sites from 13 and 17 together, at least 34 when 19 joins, and at least 7 from 23. Enumerating only those combinations finds just the missing mask described above. For a one-parameter conditional prime lift, CRT the root phase table, choose distinct roots separated by multiples of the CRT modulus, and use all primes through 99 in that modulus: the four named guards remain fixed, and at unused primes choose a common safe residue for the 14-point retained envelope. Outside the modulus each prime exceeds the number of forms. This gives an admissible 99-form family with exactly one nonadditive corner correction in its phase chart. Simultaneous prime occurrence still requires Dickson's conjecture.

## Replay

Append this to the exact replay in the linked note:
```js

const AB25=new Map;
for(const [a] of A13)for(const [b] of A17)if(pop(a|b)>=25)AB25.set(a|b,true);
const full=(1n<<45n)-1n, holes=new Set();
for(const a of AB25.keys())for(const [c] of A19)if(pop(a|c)>=34)
  for(const [d] of A23)if(pop(d)>=7){
    const e=full^(a|c|d);if(pop(e)===2)holes.add(e);
  }
if(holes.size!==1||!holes.has((1n<<35n)|(1n<<37n)))throw Error("43-site holes");
const pairs=[[[0,9,6],[8,8,8]],[[0,0,0],[9,5,9]],
             [[0,0,2],[7,2,7]],[[0,0,0],[6,16,10]]];
function missing(repair){
 return T.flatMap((_,k)=>{
   const R=P.map((p,j)=>(pairs[j][0][Math.floor(k/3)]+pairs[j][1][k%3]+
          (repair&&k===7&&j===0?2:0))%p);
   if(!P.every((p,j)=>safe(k,p,R[j])))throw Error("selected site");
   return H[k].filter(o=>!P.some((p,j)=>(R[j]+o)%p===0)).map(o=>[k+1,o]);
 });
}
if(JSON.stringify(missing(false))!=="[[8,10],[8,36]]"||missing(true).length)
  throw Error("one-corner repair");
let max19=0;
const E = k=>new Set(P.slice(0,3).reduce((ss,p)=>ss.flatMap(x=>
  Array.from({length:p},(_,i)=>i).filter(r=>safe(k,p,r)).map(r=>x|mask(k,p,r))),[0n]));
for(const x of E(0))max19=Math.max(max19,pop(x));
if(max19!==4)throw Error("independent obstruction through 19");
```
