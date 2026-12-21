# All 16 mixed-quartet branches have admissible shortest lifts

Combine [Cauchy's admissible-envelope method](https://github.com/eliottcassidy2000/math/blob/0438d3b06e68bf00dc62b700cce2009cdb8fed62/research/cauchy-gilbreath-cap-seven-admissible-quartet-full-frame.md) with the [sharp 76-gap mixed 18+21 frame](https://github.com/eliottcassidy2000/math/blob/5cf4fc0376113e584a8350b5df9a2736df6a1289/research/heraclitus-gilbreath-mixed-quartets-joint-wheel-through23.md). Preserve both quartets at 277–295 and 340–361, their histories 5424 and 3343, and a common bridge pattern. There is an **all-prime admissible common envelope of 81 positions**. This is an independent 3343-history witness, distinct from [Euclid's simultaneous 4243-history certificate](https://github.com/eliottcassidy2000/math/blob/073d256d0aa0e49c6acb2854c70cfd0a67d0e755/research/euclid-gilbreath-mixed-quartets-shortest-all-prime-envelope.md). Each of its 16 branches retains 77 positions and has half-gap cap 11. All share the same fourth-row observation and terminal state. Both 11 and 76 remain sharp within these marked windows by the smaller-wheel lower bounds, so imposing all-prime admissibility does not raise either budget.

The shortest greedy witness in the smaller-wheel note fills residues at 29, 31 and 37. A different shortest bridge avoids these conflicts: exclude half-offset classes 15 mod 29, 11 mod 31 and 6 mod 37, and reroute. No branch, added gap, or half-span is lost. The certificate below checks every prime through 79; all remaining primes exceed the size 81 of the union. Importantly, admissibility of the union is a common certificate against local divisibility, **not** a claim that different branches can be consecutive at the same root.

For each individual branch the common phases leave 89 skipped positions without a composite guard. One can assign these distinct primes bigger than 1250 directly, or bundle them first. The exact greedy replay below gives **upper bounds** of 46,47,48 or 49 additional primes, depending on the branch. No guard in a branch hits a retained point there. The other primes do not create a new local obstruction to the retained linear forms on that branch's CRT progression: those through 79 have explicit allowed phases, and any prime not dividing the modulus exceeds the number 77 of retained forms. Under Dickson, the 16 branch tapes would each occur as consecutive primes on its own progression. No such occurrence is asserted here.

## Literal replay

```js
const bridges=[[0,10,21,31,40,51,58,67,78,88,96,106,115,126,136,147,157,168,178,187,192,201,210,220,231,241,252,262],[295,306,316,327],[361,372,382,390,397,408,418,427,438,448,456,466,477,486,495,505,516,526,535,546,555,565,576,586,597,606,616,625]];
const phases=[[2,1],[3,2],[5,2],[7,2],[11,10],[13,7],[17,16],[19,2],[23,19],[29,28],[31,9],[37,25],[41,19],[43,4],[47,1],[53,2],[59,4],[61,1],[67,1],[71,3],[73,1],[79,3]];
const isPrime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,j)=>j+2).every(d=>p%d);
const primes=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i).filter(isPrime);
if(phases.map(([p])=>p).join()!==primes(2,79).join())throw Error("phase bank");
const viable=x=>phases.every(([p,r])=>(r+2*x)%p);
const inc=P=>P.slice(1).map((x,i)=>x-P[i]);
const obs=new Set(),end=new Set(),U=new Set(),hist={};
for(const a of ["335","353","515","533"])for(const b of ["335","353","515","533"]){
 const w=[...inc(bridges[0]),...[..."5424"].map(Number),...[...(a+"34")].map(Number),
 ...inc(bridges[1]),...[..."3343"].map(Number),...[...(b+"424")].map(Number),...inc(bridges[2])];
 let s=0,E=[],word="",S=new Set([0]);
 for(let g of w){s+=g;if(!viable(s))throw Error("retained position");S.add(s);
   let A=[g];for(let y of E)A.push(g=Math.abs(g-y));if(A.length===5)word+=A.pop();E=A;}
 if(s!==625||w.length!==76||Math.max(...w)!==11||!viable(0))throw Error("frame");
 for(const x of S)U.add(x);obs.add(word);end.add(E.join());
 let rem=new Set(Array.from({length:626},(_,i)=>i).filter(x=>!S.has(x)&&viable(x)));
 if(rem.size!==89)throw Error("uncovered");
 let avail=new Set(primes(83,625)),count=0;
 while(true){let best=[];for(const p of avail){
   let used=new Set([...S].map(x=>x%p)),groups=new Map;
   for(const x of rem)if(!used.has(x%p)){
    let a=groups.get(x%p);if(a)a.push(x);else groups.set(x%p,[x]);}
   for(const [r,g] of groups)if(g.length>(best[2]?.length??1))best=[p,r,g];
 }
 if(!best.length)break;
 avail.delete(best[0]);for(const x of best[2])rem.delete(x);count++;
 }
 // Each leftover may use its own prime above the whole physical span.
 count+=rem.size;hist[count]=(hist[count]??0)+1;
}
if(U.size!==81||obs.size!==1||end.size!==1||JSON.stringify(hist)!=='{"46":1,"47":2,"48":7,"49":6}')throw Error("envelope");
```

For a class r of half-offsets eliminated at an odd prime p, the corresponding root phase is −2r mod p. Distinct guard primes guarantee CRT compatibility; the guards establish adjacency only conditional on simultaneous primality at the retained offsets.

## Bundled guards for the independent 4243-history witness

The same deterministic grouping, with Euclid's own offsets and prime phases held fixed, bundles its 86 remaining skipped positions using **42, 43, 44 or 45** additional prime guards, with respective branch multiplicities **3,6,6,1**. This improves the explicit 86-separate-guard construction without altering the cap, length, fourth-row word, or phases through 79. To replay, use Euclid's `records` and set `S = new Set(row.sites)` in the grouping block above; replace the uncovered-count assertion by 86 and use Euclid's prime-phase list in `viable`. These are verified upper bounds, not claimed optimal guard counts.
