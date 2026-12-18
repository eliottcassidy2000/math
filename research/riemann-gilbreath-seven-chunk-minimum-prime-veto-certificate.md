# Eight extra primes certify the seven-chunk inventory veto

Start from [Weil's census of the fixed seven-chunk inventory](https://github.com/eliottcassidy2000/math/blob/f9d1b256aec39c217c0d4b61347b52221c4239bc/research/weil-gilbreath-seven-chunk-inventory-prime-veto.md), with suffix (15,0), upper inventory of (18,33,47,49,56), fixed lengths, and the 16 sites used there. Retain the original wheel {3,5,7,13}. Exactly 1,690 of the 35,784 words remain. Among primes ≤107 outside that wheel:

* Exactly **eight** additional primes are needed to reject all those words. One bank is **{11,17,23,29,31,37,41,107}**.
* Exactly **25** size-eight banks work. Their common primes are **11, 23, 29, 107**.
* Only 107 occurs as a singleton obstruction across the whole candidate prime band. Its unique survivor through 103 is 2544948998159. The other common primes are necessary for *optimality*, not for an arbitrary-sized certificate.

This is a minimum-size certificate **within the prime cap 107** for this one inventory, not for other seven-chunk fibers or all spacing-150 windows.

## A compact lower certificate

Each row below is an original-wheel survivor; the displayed finite set is exactly which extra primes up to 107 divide at least one of its marked sites.
```
2544948998159  :107
4051045720079  :29,31
1298300616719  :17,47
1221565743119  :23,73
2361187426319  :37,41,53
3232224579599  :11,19,47
1245264011279  :11,17,101
4296359051279  :11,71,89
1302300360719  :17,29,53
1110903148559  :17,41,89
1231261466639  :23,41,59
3172185411599  :29,47,71,101
2209995382799  :17,19,59,83
1503422111759  :31,37,41,97
2222913265679  :29,59,97,103
3987034763279  :19,37,47,59,83
3704480374799  :17,31,53,61,103
3901613993999  :19,37,47,53,101
4021444603919  :31,43,53,61,83,97
3185841311759  :41,47,67,71,73,79,101
```
Those 20 rows already have no seven-prime hitting set. The full census has 1,656 distinct prime masks, of which 136 are inclusion-minimal. The optimum list comes from branching on any unhit mask: every completion must include one of its primes. Superset masks add no constraints. The full and reduced certificate are small enough to replay without testing all subsets of the original 35,784 words.

## Replay

Use the upstream inventory enumeration to obtain `all` and `shifts`; then replace the initial-interval veto by:
```js
const legacy=[3,5,7,13], p=[11,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107];
const eligible=[...all].filter(n=>legacy.every(q=>shifts.every(h=>(n+BigInt(h))%BigInt(q))));
const masks=new Set(eligible.map(n=>p.reduce((m,q,j)=>m | (shifts.some(h=>(n+BigInt(h))%BigInt(q)===0n)?1<<j:0),0)));
function pc(x){let n=0;for(;x;x&=x-1)n++;return n}
const basis=[];for(const m of [...masks].sort((a,b)=>pc(a)-pc(b)))if(!basis.some(s=>(s&m)===s))basis.push(m);
let best=24,sol=new Set(),seen=new Set();
function walk(s){
 if(pc(s)>best||seen.has(s))return;seen.add(s);
 const m=basis.find(r=>!(r&s));
 if(m===undefined){if(pc(s)<best){best=pc(s);sol.clear()}sol.add(s);return;}
 if(pc(s)===best)return;
 for(let x=m;x;x&=x-1)walk(s|(x&-x));
}
walk(0);
const common=p.filter((_,j)=>[...sol].every(m=>m>>j&1));
if(eligible.length!==1690||masks.size!==1656||basis.length!==136||best!==8||sol.size!==25||common.join()!=='11,23,29,107')
 throw Error(JSON.stringify({eligible:eligible.length,masks:masks.size,basis:basis.length,best,count:sol.size,common}));
```

This separates the largest prime that must appear in a veto certificate from the smallest number of named prime checks. It says nothing about which candidates in another inventory are prime.
