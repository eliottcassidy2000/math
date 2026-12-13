# Cap 12: three boxes first fit at span 292, but a mixed-phase prime-five bridge loses a bit

Continue the [span-82 two-box result](https://github.com/eliottcassidy2000/math/commits/main/?path=research/gauss_gilbreath_cap12_prime5_two_switch_span82_20261213.md). Call a box geometrically eligible if it is b+{0,10,18 or 22,30,40}; its hidden choice need not remain visible at 5 in the whole tape.

## Exact three-box span

The common-union conditions at 3 and 7 force bases 0,42j,42k up to translation, and at 5 at most two admissible base classes separated by ±2. Thus k≥5. For k=5, only j=1 or 4 survive mod 5. Both triples of bare boxes (starts 0,42,210 or 0,168,210) cover all residues mod 13 and are impossible. Hence the span is at least 42·6+40=292.

This is attained with bases 0,42,252. Between the second and third boxes add fixed labels
`94,100,112,124,130,142,150,162,168,178,190,198,208,220,228,240`.
The gap from the first box to the second is 2; the quoted bridge from 82 to 252 has all gaps ≤12. Every setting has the same first difference row. The full union has 34 labels, so ordinary residue checks through 31 certify common admissibility and every larger prime automatically has a missing class. Some of the bridge labels erase the mod-5 response of the second phase. The span result counts erased boxes, not the order of a mod-5 interaction.

## No fully responsive mixed-phase triple at this cap, at any span

Suppose the bases use both permitted residue classes and the mod-5 factor depends on every bit. Both occupied base classes are fixed. One option of each box hits a fixed base class and the other hits one of the two remaining possible variable classes; which variable class depends on the base. To keep all bits responsive, **neither variable class can be hit by any filler**. The fifth class is excluded by common admissibility. Thus the bridge between boxes has fillers in the two base classes only.

Translate the first box base to zero. Allowed fillers have residues not 2 mod 3, not 6 mod 7, and mod 5 in {0,2} or {0,3}. Inspect the period-210 list of even points. In either case there are precisely two gaps larger than 12, both 18, and the longest remaining component has span 92. The phase-transition cost from the earlier proof guarantees a raw base displacement ≥168 somewhere in a sequence of three or more boxes: at most one cheap transition of size 42 can precede either a reverse or a same-phase transition, and larger transitions only strengthen the bound. The bridge between the end of that box and the start of the next must span ≥128, both endpoints in the allowed filler residue set. It cannot fit inside a component of span 92. Thus at raw gap cap 12 full prime-five dependence across three or more boxes, if possible, must use a *single* base phase mod 5. This does not bound higher-order interactions from other primes.

## Short replay

```js
const assert=(b,s)=>{if(!b)throw Error(s);}, box=b=>[0,10,18,22,30,40].map(t=>b+t);
const d=[94,100,112,124,130,142,150,162,168,178,190,198,208,220,228,240];
const U=[...box(0),...box(42),...d,...box(252)];
const primes=[2,3,5,7,11,13,17,19,23,29,31];
assert(U.length===34&&primes.every(p=>new Set(U.map(x=>x%p)).size<p),"union");
assert([82,...d,252].slice(1).every((x,i)=>x-[82,...d,252][i]<=12),"bridge cap");
for(const b of [42,168])assert(new Set([...box(0),...box(b),...box(210)].map(x=>x%13)).size===13,"short union fails");
for(const s of [2,3]){
 const w=Array.from({length:105},(_,i)=>2*i).filter(x=>x%3!==2&&x%7!==6&&(x%5===0||x%5===s));
 const breaks=[];
 for(let i=0;i<w.length;i++){let a=w[i],b=i+1<w.length?w[i+1]:w[0]+210;if(b-a>12)breaks.push([a,b]);}
 assert(breaks.length===2&&breaks.every(([a,b])=>b-a===18),"wheel cuts");
 const lens=[breaks[1][0]-breaks[0][1],210+breaks[0][0]-breaks[1][1]];
 assert(Math.max(...lens)===92,"component spans");
}
```
