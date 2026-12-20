# Cap seven: when the 68-gap switch graph disappears from the parity wall

The [sharp admissible 68-gap family](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md) has 3,904 words. In the [switch graph](https://github.com/eliottcassidy2000/math/blob/1c5c8d88ceb4f9e1db1776431661ca7260b39c0d/research/hardy-gilbreath-68-gap-word-switch-components.md) adjacent unequal swaps preserve the named CRT phase. The first nontrivial parity observation has its first **new** collisions at depth 46, although every initially visible individual switch remains detectable through depth 62.

For odd half-gaps g_i in {1,3,5,7}, set z_i=((g_i−1)/2) mod 2. Let D be adjacent XOR. The full gaps are 2g_i. Their first absolute-difference row is divisible by four, and its quarter has parity D z. At every depth d≥1 the quarter of the full-gap absolute-difference row has parity D^d z. Depth zero is the preparatory second binary digit of the half-gap. Reading only the parity of g itself would be constant and would miss the phenomenon.

| Depth | Distinct binary rows | Largest fiber | Distinct (phase,row) pairs | Largest phase-marked fiber |
|---:|---:|---:|---:|---:|
| 0 through 45 | 704 | 8 | 928 | 8 |
| 46 | 512 | 16 | 640 | 16 |
| 63 | 14 | 416 | 20 | 416 |
| 64 | 8 | 832 | 20 | 416 |
| 67 | 2 | 2,240 | 8 | 832 |

Equal rows stay equal after another XOR. The unchanged counts at depths 0 and 45 therefore prove no intermediate merger, with or without the phase mark. A same-phase merger at depth 46 has changed positions (zero-based) 8,9,43,44,56,57,59,60 in the initial binary words, at half-coordinate phase 17806185. Its two 45th rows are 01011000010011110100110 and 10100111101100001011001; they are complements, so the next row erases the distinction. Thus testing one switch at a time misses the earliest new aliases.

## Exact switch lifetimes

Of the 8,672 undirected edges, 3,520 already agree at depth zero, 3,488 first agree at depth 63, and 1,664 first agree at depth 67. For a visible switch at positions i,i+1, output position j changes by the parity of binomial(d+1,i+1−j). At depth 62 its stencil has all 64 entries, so at least one of the six output cells detects *any* such switch on the 68-site board. At depth 63 precisely i≤3 or i≥63 can survive, because d+1=64 has only endpoint binomial entries mod two. The visible extremal edges in that boundary range occur only at i=1,65 (832 each). At depth 66 the support of the stencil is 0,1,2,3,64,65,66,67, so both still survive. At depth 67 neither survives: its support is 0,4,64,68. This explains the sharp last two drops independently of iterative parity propagation.

Input for the exact checker below is the array `words` from the first section of the [six-phase executable traceback](https://github.com/eliottcassidy2000/math/blob/5ecb5f70b6b26f0105dd3775693ba3566a4f0aa1/research/gilbreath-cap7-no-68-run-through-223e18.md), stopping just before `const group={}`. The sieve and certificate concern admissible shapes, not existence of actual consecutive-prime windows. In fact [Hadamard independently excludes this length for actual starts through 10²²](https://github.com/eliottcassidy2000/math/blob/6772f26ffb249b447ad7494dcb67dfe4c714a4e8/research/hadamard-gilbreath-cap-seven-68-excluded-through-ten-sextillion.md). The parity ledger adds no height exclusion.

```js
function audit(words) {
 const gap=p=>p.slice(1).map((x,i)=>x-p[i]);
 const initial=g=>g.map(x=>(x>>1)&1), D=x=>x.slice(1).map((v,i)=>v^x[i]);
 const gs=words.map(z=>gap(z.p)), set=new Map(gs.map((g,i)=>[g.join(""),i]));
 const raw=Array.from({length:68},()=>new Map()), marked=Array.from({length:68},()=>new Map());
 const add=(M,k)=>M.set(k,1+(M.get(k)||0));
 const E={}, sites={};
 for(let i=0;i<gs.length;i++){
  const g=gs[i],start=words[i].start;
  for(let x=initial(g),d=0;d<68;d++,x=D(x)){
   add(raw[d],x.join(""));add(marked[d],start+":"+x.join(""));
  }
  for(let j=0;j<67;j++)if(g[j]<g[j+1]){
   const h=g.slice();[h[j],h[j+1]]=[h[j+1],h[j]];
   const k=set.get(h.join(""));if(k===undefined)continue;
   if(start!==words[k].start)throw Error("phase changed");
   let x=initial(g).map((v,k)=>v^initial(h)[k]),depth=0;
   if(x.some(Boolean))sites[j]=(sites[j]||0)+1;
   while(x.some(Boolean)){x=D(x);depth++;}
   E[depth]=(E[depth]||0)+1;
  }
 }
 const pairs=d=>[raw[d].size,Math.max(...raw[d].values()),marked[d].size,Math.max(...marked[d].values())];
 const want={0:[704,8,928,8],45:[704,8,928,8],46:[512,16,640,16],63:[14,416,20,416],64:[8,832,20,416],67:[2,2240,8,832]};
 for(const [d,v] of Object.entries(want))if(pairs(+d).join()!=v.join())throw Error("fiber ledger "+d);
 if(JSON.stringify(E)!=='{"0":3520,"63":3488,"67":1664}')throw Error("edge ledger");
 const sitesExpected={"1":832,"8":640,"13":128,"23":832,"30":144,"36":144,"43":832,"53":128,"58":640,"65":832};
 if(JSON.stringify(sites)!==JSON.stringify(sitesExpected))throw Error("site ledger");
 return {E,sites,want};
}
audit(words);
```
