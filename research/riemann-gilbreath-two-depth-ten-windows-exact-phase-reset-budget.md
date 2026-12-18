# Two maximally overlapping ten-windows require exactly 34 prime-phase resets

A depth-ten passing window is tested at every prime that is individually permissive at depth ten. Use the [minimum separation](https://github.com/eliottcassidy2000/math/blob/3244594d/research/riemann-gilbreath-hub-equal-window-minimum-overlap-lags.md) of six returns, so the pair shares four physical returns. A reset at p means neither relative phase can be chosen to be the same **absolute** starting residue: there is no phase avoiding every endpoint in the union of both windows at p. The tape is still required to pass the two separate windows. The periodic witness for [local depth-ten packing](https://github.com/eliottcassidy2000/math/blob/9e5ea9fe950aaf8fb4631700fb47a7c74bb7ebd1/research/riemann-gilbreath-tight-spacing-runs-and-density.md) did not quantify this cost.

The minimum is **34**, in three parts:

1. At 28 primes the unrestricted single-prime capacity is 10–15, so no 16-return tape can keep a shared phase. These primes are `257,277,283,293,307,313,317,331,337,353,359,367,373,379,389,397,401,409,419,439,443,457,461,499,509,523,557,587`.
2. At **431, 571, 599**, each capacity is at least 16, but a common phase at even one of them is incompatible with the full pair of local depth-ten banks.
3. At least **three further primes** must reset. There are exactly six possible sets of the three extras, and each includes **677**.

The three extra primes and an attaining word tape are:
```
347,433,677: 41,3,12,104,4,105,17,9,14,102,41,84,20,75,15,8
347,463,677: 77,0,0,32,15,99,17,9,86,102,41,72,20,3,15,6
463,541,677: 5,72,12,32,75,99,17,9,86,102,41,72,20,3,15,6
347,541,677: 3,0,12,31,77,99,17,9,17,66,77,72,20,51,17,6
541,647,677: 5,72,12,32,75,99,17,9,86,102,41,72,92,3,15,0
347,677,751: 89,0,15,104,15,63,17,9,50,102,0,63,20,3,84,32
```

Each tape was checked by raw endpoint residue occupancy for all 356 individually eligible primes between 13 and 2881. Larger primes cannot be filled by at most 2881 union endpoints. The five original wheel primes have a shared phase by the compiler, since 60060 is a multiple of each and every hub word admits the named wheel phase. For primes not individually eligible at depth ten no reset is counted; those primes never had a local phase to synchronize.

## Exact replay

Use the `blocks` compiler and `prepare,witness` from the [three-window replay](https://github.com/eliottcassidy2000/math/blob/93ee19f47cf83c9d12c08475c0ea77172b6a127c/research/riemann-gilbreath-three-window-overlap-and-single-read-repairs.md). A prime omitted from a length-16 bank either has no phase or has a universal box; distinguish the two as follows. For each prime p and residue r, mark the return possible iff all mandatory offsets avoid zero, and in each optional block some menu member avoids zero. The longest run of possible residues stepping by 60060 is the individually permissive capacity. Clip at one full prime period (all tested p exceed 13, and the mandatory offset 0 precludes an unbroken cycle). A prime of capacity below 10 is excluded. A prime of capacity 10–15 is counted immediately. A prime of capacity at least 16 that is absent from `prepare(blocks,16).banks` has a universal box. The remaining bank is exactly the common-phase options; all its primes here are at most 1801, although the search must not assume that cutoff.

```js
const h10=prepare(blocks,10), h16=prepare(blocks,16), full=h16.whole;
const local=[0,6].flatMap(s=>h10.banks.map(([p,H])=>{
 const k=BigInt(15*s);
 return [p+s/100,H.map(x=>(x<<k)|(full^(h10.whole<<k)))];
}));
function ok(extra){
 const [z]=witness({whole:full,nz:h16.nz,banks:local.concat(extra)},100000);
 if(z==="cap")throw Error("inconclusive"); return z!=="0";
}
const alone=h16.banks.filter(x=>!ok([x])).map(x=>x[0]).sort((a,b)=>a-b);
if(alone.join()!=="431,571,599")throw Error("isolated");
const opt=h16.banks.filter(([p])=>!alone.includes(p));
let best=opt.length, winners=[], seen=new Set();
function branch(D){
 if(D.length>best)return;
 const key=D.map(x=>x[0]).sort((a,b)=>a-b).join(",");
 if(seen.has(key))return; seen.add(key);
 let B=opt.filter(x=>!D.includes(x));
 if(ok(B)){
   if(D.length<best){best=D.length;winners=[];}
   winners.push(key);return;
 }
 if(D.length===best)return;
 for(const o of opt){
  if(!B.includes(o))continue;
  const C=B.filter(x=>x!==o);
  if(!ok(C))B=C;
 }
 // Any successful extension of D must hit this inconsistent subbank.
 for(const o of B)branch([...D,o]);
}
branch([]);
if(best!==3||winners.sort().join(";")!=="347,433,677;347,463,677;347,541,677;347,677,751;463,541,677;541,647,677")throw Error("optimal resets");
```

This is a finite modular synchronization cost, not a prime distribution estimate. The distinction from a one-prime tied-gap cutoff is the extra simultaneous cost (3), after subtracting every individually forced reset including those measured on the already-glued pair.
