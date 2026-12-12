# One shared residue opens the depth-33 gap-20 boards at prime 101

[Euclid's exhaustive size-197 and size-196 census](https://github.com/eliottcassidy2000/math/commit/4790481ff676d34d6e18b1b93105070717447de1) identifies 14 depth-33 and 14 depth-34 boards. Pairing that census with the [weighted CRT ledger](https://github.com/eliottcassidy2000/math/commit/6ad22a7782549ad306b40a3d2f2e51c8eb0386d8) gives the following sharp *first wheels for those extremal boards*, not a wheel cutoff for other sizes.

| Size and extremal depth | XOR deletion | First wheel prime | Minimum nonempty extra guards | Exact addresses in that first wheel, summed over all seven boards |
|--|--:|--:|--:|--:|
| 197, depth 33 | 393 | 101 | 2 | 18 |
| 197, depth 33 | 395 | 113 | 3 | 2,960 |
| 196, depth 34 | 393 | 113 | 3 | 9,488 |
| 196, depth 34 | 395 | 131 | 4 | 161,280 |

The first 14 boards omit 425 and 494 along with one of 393 or 395, starting from the same seven largest boards as Weil's depth-29 product. The next 14 also omit 360. Unlike two of the depth-29 boards, every board here has exactly one possible *support* for its 89-wheel precursor: its 200-site parent (which can have several addresses).

The difference 494−393 is 101. Hence 101 can guard both omissions with the same residue, and 97 can guard 425. By contrast the difference 494−395 is 99, so that saving is impossible above 89. In fact this is the only shared residue at a prime above 89 among all the additional deletion sites on any given board. The shared guard is thus an exact arithmetic asymmetry between the two physical XOR branches. For the first depth-34 branch guard 360 at 113 in addition to the previous two. For the other, 395 and 360 compete for distinct residues at 113; before 131 no other prime can guard either of them. At 131 one can guard 360, while 395 is guarded at 113, 494 at 109, and 425 at 97.

In particular, all seven depth-33 boards that appear at 101 retain half-offset 267 and all six original bases. This explicitly breaks transfer of the 267 presence guarantee from the fixed 89-wheel by the wheel through 101. There is no claim here that 101 is the first prime at which *any* board of depth greater than 19 passes that filter, or that any of these 197/196-prime-block patterns occurs. The finite guard addresses only prescribe compositeness at omitted positions; actual primality at all marks would still be required.

## Replay

Take [Nemenyi's pinned replay](https://github.com/eliottcassidy2000/math/commit/c16b3eecfb3f9941dcf51680b540a7b503f1f61a) up to its line `const primes=ps.filter(p=>p>2&&p<=89);`, including that line but not the construction of `ledger`. The following restricted union recurrence is much smaller than the full wheel: a prime can use only residues absent from the target, and there are at most 12 omissions to track. Multiplicities count all addresses, including those whose extra guard overlaps a previously omitted site. The final coverage check is literal and the four explicit lists independently certify attainability with the stated number of guards.

```js
const parents=[...[8,297,353,527,557,729].map(t=>[18,140,288,402,414,567,617,t]),[39,222,288,402,414,527,588,617]];
const pack=t=>t.reduce((m,x)=>m|ids[U.indexOf(x)],0n);
const sizes={};
for(const [i,P] of parents.entries())for(const a of [393,395])for(const N of [197,196]){
 const T=[...P,a,425,494,...(N===196?[360]:[])], Z=U.filter(x=>!T.includes(x));
 const full=(1<<T.length)-1;
 const parent=(1<<8)-1;
 if(entry(pack(T))!==(N===197?33:34)||T.includes(267))throw Error("board check");
 let m=new Map([[0,1n]]), first, firstWeight;
 const Q=N===197?(a===393?101:113):(a===393?113:131);
 const pairs=N===197?(a===393?[[97,425],[101,393]]:[[97,425],[109,494],[113,395]]):
   (a===393?[[97,425],[101,393],[113,360]]:[[97,425],[109,494],[113,395],[131,360]]);
 let covered=parent;
 for(const [p,x] of pairs){
  if(Z.some(v=>v%p===x%p))throw Error("invalid witness guard");
  T.forEach((v,j)=>{if(v%p===x%p)covered|=1<<j;});
 }
 if(covered!==full)throw Error("incomplete explicit guard assignment");
 for(const p of ps.filter(p=>p>2&&p<=Q)){
  const masks=holeset(Z,p).map(r=>T.reduce((b,x,j)=>x%p===r?b|1<<j:b,0));
  const next=new Map();
  for(const [mask,w] of m)for(const v of masks){const u=mask|v;next.set(u,(next.get(u)||0n)+w);}
  m=next;
  if(p===89&&(m.size!==1||!m.has(parent)))throw Error("89-wheel predecessor not unique");
  if(first===undefined&&m.has(full)){first=p;firstWeight=m.get(full);}
 }
 if(first!==Q)throw Error("terminal prime");
 // The only pair of new omissions with a common residue at a prime >89 is 393,494 at 101.
 const newSites=T.slice(8), shared=[];
 for(let j=0;j<newSites.length;j++)for(let k=0;k<j;k++)
   for(const p of ps.filter(p=>p>89&&p<=737))
     if((newSites[j]-newSites[k])%p===0)shared.push([newSites[k],newSites[j],p]);
 if(JSON.stringify(shared)!==(a===393?"[[393,494,101]]":"[]"))throw Error("extra collision");
 const bucket=[N,a];
 sizes[bucket]=(sizes[bucket]||0n)+firstWeight;
}
const replay=Object.fromEntries(Object.entries(sizes).map(([k,w])=>[k,String(w)]));
if(JSON.stringify(replay)!=='{"197,393":"18","196,393":"9488","197,395":"2960","196,395":"161280"}')
 throw Error("address count");
console.log(replay);
```

## The 267-filter actually breaks at the very next prime, 97

The full 97-wheel, restricted to sizes 197–200 and with 267 required, has **85,338** distinct images; **three** have depth 21 and **eight** have depth 29. None exceeds 29. This makes 97, the first prime after 89, the exact first failure of the depth-19 filter. It does not change the first prime for *depth 33*, which is 101.

One depth-29 example omits {8,18,140,288,395,402,414,425,567,617,687}. It retains all six bases and 267, and has exactly four addresses through 97, none through 89. The 97 guard is half-offset residue 37 (starting prime residue 23). One odd starting residue is 1361654435913667193653857521405570683 modulo 2305567963945518424753102147331756070. These are starts satisfying the finite sieve, not prime occurrences.

For the exhaustive check, take Nemenyi's code up to `const stats={},witness=[];` (not including that line), changing the base ledger's `pop(v)>10` pruning to `pop(v)>11`. Append:
```js
let max=0,witness97=[],h={};const seen=new Set(), mask=Array(97).fill(0n),b=ids[U.indexOf(267)];U.forEach((x,j)=>mask[x%97]|=ids[j]);
for(const m of ledger.keys())if(!(m&b))for(let r=0;r<97;r++){
 const v=m|mask[r];if(seen.has(v)||v&b||pop(v)>11||!packed.some(q=>!(v&q)))continue;
 seen.add(v);const d=entry(v);h[d]=(h[d]||0)+1;
 if(d>max){max=d;witness97=[];}if(d===max)witness97.push([r,U.filter((x,j)=>v&ids[j]),U.filter((x,j)=>m&ids[j])]);
}
if(seen.size!==85338||max!==29||h[21]!==3||h[29]!==8)throw Error("97-wheel census");
console.log(seen.size,h);
```
