# Two span-18 Gilbreath diamonds: exact composite guards

[The primitive-span census](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) gives two four-way equal-read pieces at half-gap spans 277–295 and 382–400, in the start-527 frame. The [arithmetic spacing argument](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md) explains the 105 separation before the mod-11 filter. Here we switch from keeping all paths legal to *forcing all skipped points composite* on any chosen pair of paths, without sieving out a selected point.

Let x be positive, odd, sufficiently large, and x=1081 mod 1155 (527+2·277). Consider only the windows [x,x+36] and [x+210,x+246], without prescribing what happens in the interval between them. Label the four paths A=33534, B=35334, C=51534, D=53334. Their physical offsets within either window are the common 0,22,28,36 and independent choices {6,10} and {12,16}; note that C uses 10,12 and D uses 10,16. The first wheel leaves precisely these eight sites in the first window and the corresponding eight plus 240 (offset from x) in the second. Thus every pair has twelve selected sites and five still-unclassified sites, including the common bypass at x+240.

**Result.** For every one of the 16 ordered path pairs, a larger prime wheel makes all five unselected sites composite while leaving every selected site coprime to the wheel. Minimum number of new prime moduli, with the smallest possible largest prime among that minimum in parentheses:

| first / second | A | B | C | D |
| --- | ---: | ---: | ---: | ---: |
| A | 3 (23) | 3 (23) | 4 (29) | 3 (103) |
| B | 3 (107) | 3 (53) | 3 (23) | 3 (23) |
| C | 3 (23) | 3 (19) | 4 (29) | 3 (103) |
| D | 3 (107) | 3 (107) | 3 (23) | 3 (19) |

A prime p≥13 and a residue r for x remove precisely the unselected offsets u satisfying u+r=0 mod p, and are allowed only if no selected v satisfies that congruence. Enumerate the allowed nonempty removal masks prime by prime, keeping the smallest certificate for each union; on ties retain the earlier certificate, so the largest prime is also minimized. This rule is exact because CRT imposes no further constraints on distinct primes. For p>246 each mask is a singleton, and five distinct primes 251,257,263,269,271 can replace any larger primes used in an optimum (at most five guards are ever necessary). This proves the finite search suffices without an a priori largest-prime hypothesis.

For example A,A uses x=8 mod 13, 1 mod 17, 13 mod 23: respectively these mark offsets 226; 16,220; 10,240. The two windows can therefore have those five skipped sites certified composite by *three* independent local conditions, but the same conclusion takes four for A,C and C,C. The underlying difference-label group does not detect this cost.

**What is still missing.** On the progression for each certificate, the twelve selected sites form an admissible tuple of affine linear forms. For p dividing the progression modulus they are nonzero by construction. All primes p≤11 divide the progression modulus (including 2 for odd x), and every other prime is >12, so twelve roots cannot exhaust its residue classes. If those twelve forms are simultaneously prime, each prescribed path is a block of actual consecutive primes inside its own window. This proves an exact local sieve lifting, not simultaneous primality, not consecutiveness across the gap between windows, and not Gilbreath.

## Replay
```javascript
const A=["33534","35334","51534","53334"].map(w=>{let u=0;return [0,...[...w].map(g=>u+=2*Number(g))]});
const M=[3,5,7,11], x0=1081, shift=210, keep=[];
for(const s of [0,shift])for(let a=0;a<=36;a+=2)
  if(M.every(p=>(x0+s+a)%p))keep.push(s+a);
const primes=Array.from({length:273},(_,p)=>p).filter(p=>p>=13&&
  Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
let result=[];
for(const a of A)for(const b of A){
  const yes=[...a,...b.map(v=>v+shift)], no=keep.filter(v=>!yes.includes(v));
  let D=Array(1<<no.length); D[0]=[];
  for(const p of primes){
    const masks=new Map();
    for(const u of no)if(yes.every(v=>(u-v)%p!==0)){
      const m=no.reduce((h,v,i)=>h|((v-u)%p===0?1<<i:0),0);
      masks.set(m,(p-u%p)%p);
    }
    let E=D.slice();
    for(let i=0;i<D.length;i++)if(D[i])for(const [m,r] of masks)
      if(!E[i|m]||D[i].length+1<E[i|m].length)E[i|m]=[...D[i],[p,r]];
    D=E;
  }
  const z=D.at(-1);
  if(!z||yes.some(v=>z.some(([p,r])=>(v+r)%p===0))||
     no.some(v=>z.every(([p,r])=>(v+r)%p!==0)))throw Error("bad guard");
  result.push([z.length,z.at(-1)[0]]);
}
if(JSON.stringify(result)!==JSON.stringify([[3,23],[3,23],[4,29],[3,103],[3,107],[3,53],[3,23],[3,23],[3,23],[3,19],[4,29],[3,103],[3,107],[3,107],[3,23],[3,19]]))throw Error("frontier");
console.log(result);
```
