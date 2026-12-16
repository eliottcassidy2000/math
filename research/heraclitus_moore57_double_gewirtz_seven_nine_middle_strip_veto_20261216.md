# A marked Gewirtz row cannot have seven or nine middle-displacement strips

Conditional on a degree-57 Moore edge with two Gewirtz ends. The [binary seam law](https://github.com/eliottcassidy2000/math/blob/5f0aedf7896d031138de2007dd09be6cba924fd9/research/moore57-double-gewirtz-even-seam-and-binary-palette-rank.md) requires the ten marked strip masks on each row to XOR to zero. The [opposite-adjacency syndrome](https://github.com/eliottcassidy2000/math/blob/7983e2311f0cf8f0dc3611769e3d1fed4b90a48f/research/weil-moore57-double-gewirtz-displacement-syndromes.md), found in parallel, vanishes on every middle strip. Add one extra bit that separates the middle type even among masks whose adjacency syndrome vanishes. It excludes *exactly seven* or *exactly nine* strips of displacement 14 in any ten-strip row or column. No common palette or rank bound is used.

## Augmented syndrome

Use the fixed 56-slot Gewirtz labeling from the [pinned GAP action](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165). Let K be the opposite Gewirtz adjacency over F₂ and b the 56-bit mask `0x0d06b70686`, low bit at slot 1. For a displacement mask m define the linear register S(m)=(Km,b·m). Directly Kb=1. Computing S on every derangement in the full action (80,640 total permutations) gives 2,857 signatures at weight 8, exactly one at weight 14, and 386 at weight 20. That single middle signature is τ=(0,1); it is absent from the other two banks. In particular the extra bit is not recoverable from Km even on actual masks: some weight-8 or weight-20 masks give (0,0).

Write O for the union of the weight-8 and weight-20 signature sets. For one nonmiddle strip, zero total would require τ∈O. For three nonmiddle strips, zero would require a+c+e=τ with all three in O. The full check of a,c in O finds no e=a+c+τ in O; repetitions are allowed in the test. Hence 9 and 7 middle strips are forbidden. More generally a single unknown strip can be rejected or forced to be middle by this augmented signature when mere adjacency syndromes are inconclusive.

The exact replay also exhibits ten **distinct actual displacement masks** with five middle and five nonmiddle masks, with full XOR zero. They are not shown to belong to a jointly compatible strip bank: the example only says that mask membership plus one parity constraint cannot rule out five. It does not remove a global overlap value or establish a circuit decomposition with any additional property.

## Reproducible finite check

The generator and 560-pair orbital bootstrap below is the same labeling as the cited pinned GAP action and the prior marked displacement census. The augmented test follows it. All arithmetic is integral bit operations; low slot numbering is fixed.
```js
const generators = ["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const n=56, id=Array.from({length:n},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[], seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++) for(const g of gens) add(all[i].map(v=>g[v]));
if(all.length!==80640) throw Error("group size");
let mark;
for(let b=1;b<n;b++){
  const orb=new Set(all.map(p=>n*p[0]+p[b]));
  if(orb.size===560){mark=orb;break;}
}
if(!mark) throw Error("missing mark");


function pa(x){let v=0;while(x){v^=1;x&=x-1n;}return v;}
const H=id.map(i=>id.reduce((m,j)=>mark.has(i*n+j)?m|(1n<<BigInt(j)):m,0n));
const b=0xd06b70686n, tag=1n<<56n;
if(!H.every(h=>pa(h&b)===1))throw Error("probe");
function sig(m){let v=H.reduce((s,h,i)=>s|(BigInt(pa(m&h))<<BigInt(i)),0n);return v|(BigInt(pa(m&b))<<56n);}
const K={8:new Set,14:new Set,20:new Set}, W={8:new Set,14:new Set,20:new Set};
for(const p of all)if(!p.some((a,i)=>a===i)){let d=0,m=0n;
 for(let i=0;i<n;i++)if(mark.has(n*i+p[i])){d++;m|=1n<<BigInt(i);}
 W[d].add(m);K[d].add(sig(m));
}
if([K[8].size,K[14].size,K[20].size].join()!=="2857,1,386")throw Error("signature census");
if(!K[14].has(tag)||K[8].has(tag)||K[20].has(tag))throw Error("one-outlier veto");
const O=new Set([...K[8],...K[20]]);
for(const a of O)for(const c of O)if(O.has(a^c^tag))throw Error("three-outlier veto");
const five=["80000820000c83","2553b3120a3120","2044004104240","20282000000e8","100484420240"].map(x=>BigInt("0x"+x));
const mid=["84001b80e1882","2401b003014509","210b54005040c8","8c0e5009120180","2401c800156188"].map(x=>BigInt("0x"+x));
if(five.some(m=>!W[8].has(m)&&!W[20].has(m))||mid.some(m=>!W[14].has(m))||
 [...five,...mid].reduce((s,m)=>s^m,0n)!==0n)throw Error("sharpness mask words");

```
