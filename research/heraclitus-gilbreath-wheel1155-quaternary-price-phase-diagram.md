# The span-18 wheel has three four-way sites but only two are worth using

This extends [Euler's primitive gluing census](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) in the **same** wheel-1155, fourth-row, span-625 frame, starting at residue 527 and with primitive span cut off at 18. It is a price-sensitivity result for the finite compiler, not a statement about consecutive primes or about optimal unmarked tapes.

The full primitive census contains exactly **three** four-way sites. Their offsets from the start (measured in cumulative half-gaps, as in the compiler) are [172,190], [277,295], [382,400]. They are spaced by 105. Every site gives the same four local alternatives `33534, 35334, 51534, 53334`, and the same incoming and outgoing register apart from the residue coordinates. They are distinct possible placements in the fixed span.

Retain all ordinary and smaller primitive pieces, and give every four-way piece a common numerical price z rather than its literal multiplicity four. The best weighted packing using **exactly q** four-way sites has value C_q z^q, with the following exact co-factors and maximizing full lengths:

| q | C_q | Full lengths attaining C_q |
|---:|---:|---:|
| 0 | 2^16·3^6 | 173–214 |
| 1 | 2^16·3^5 | 173–213 |
| 2 | 2^16·3^4 | 173–211 |
| 3 | 2^15·3^3 | 173–210 |

Therefore the exact phase diagram is:
- 0<z<3: use none.
- z=3: use zero, one or two, all tied.
- 3<z<6: use two.
- z=6: two and three tie.
- z>6: use all three.

The actual price z=4 falls strictly in the two-piece regime. Moreover **both late locations are compulsory** in every optimum: forbidding either [277,295] or [382,400] reduces the literal maximum from 84,934,656 to 63,700,992. Forbidding both reduces it to 47,775,744. The early occurrence at [172,190] is therefore not another free factor of four. The cost of inserting it after optimizing the two late sites is a factor of six in the rest of the packing.

## Exact dynamic program and replay

Use the exact automaton and primitive list `P` from the [source replay](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md); its frame lies below the wheel length, so a residue fixes the cumulative span in this frame. A state now carries one extra coordinate q. Ordinary moves have factor one; a primitive with two or three alternatives multiplies as before; a four-way one increases q and costs one in the co-factor computation. For each state and q retain the best co-factor and the union of maximizing length masks. Every move advances cumulative span, so induction on span gives the exact optimum at each q. This is not a heuristic reweighting of the single attaining path.

Replace Euler's final `run` and assertions with the following replay, leaving everything through the construction of `P` intact:

```js
function sweep(K, allowed=()=>true, countQ=x=>x.paths.length===4){
 const D=Array.from({length:626},()=>new Map),G=new Map;
 for(const x of P)if(x.to-x.from<=K&&allowed(x)){const i=id.get(x.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(x);}
 function init(p,E,s,k){if(k===4){let i=id.get([p,...E].join());D[s].set(i*64,{v:1n,L:16n,path:[]});return;}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
 }init(527,[],0,0);
 for(let s=0;s<625;s++)for(const [i64,old] of D[s]){
  const i=Math.floor(i64/64),q=i64%64;
  function put(j,u,len,c,Z){if(s+u>625)return;const s1=s+u,b=old.L<<BigInt(len),nq=q+(Z&&countQ(Z)?1:0),key=64*j+nq,m=D[s1],a=old.v*BigInt(Z&&countQ(Z)?1:c),o=m.get(key);
   if(!o||a>o.v)m.set(key,{v:a,L:b,path:Z&&countQ(Z)?old.path.concat([[Z.from,Z.to,Z.paths]]):old.path});else if(a===o.v)o.L|=b;
  }
  for(const a of T[i])for(const j of a)put(j,S[j][1],1,1,null);
  for(const a of G.get(i)||[])put(id.get(a.end.join()),a.to-a.from,a.paths[0].length,a.paths.length,a);
 }
 let R=[];for(const [i64,o] of D[625]){let q=i64%64,r=R[q];if(!r||o.v>r.v)R[q]={...o};else if(o.v===r.v)r.L|=o.L}
 return R.map(o=>{let L=[];for(let i=0,v=o.L;v;i++,v>>=1n)if(v&1n)L.push(i);return {v:o.v.toString(),L,path:o.path}});
}

const Q=P.filter(x=>x.paths.length===4).map(x=>x.from).sort((a,b)=>a-b);
if(Q.join()!=="172,277,382")throw Error("four-way sites");
const Z=sweep(18),expect=["47775744","15925248","5308416","884736"];
if(Z.map(x=>x.v).join()!==expect.join())throw Error("co-factor");
for(let q=0;q<4;q++){
 const h=[214,213,211,210][q];
 if(Z[q].L.join()!==Array.from({length:h-172},(_,i)=>173+i).join())throw Error("length range");
}
const best=R=>R.reduce((b,x,q)=>{let v=BigInt(x.v)*4n**BigInt(q);return v>b?v:b},0n);
for(const s of [277,382]){
 if(best(sweep(18,x=>x.paths.length!==4||x.from!==s))!==63700992n)throw Error("single ablation");
}
if(best(sweep(18,x=>x.paths.length!==4||![277,382].includes(x.from)))!==47775744n)throw Error("double ablation");
```

Useful distinction: the local third-to-fourth-row change adds a new word to each local list. The global span constraint controls which placements can pay that new degree of freedom together. This is why counting the three candidate sites and multiplying by four three times gives the wrong answer.

## Site-by-site prices actually separate

Track a three-bit mask instead of q, with A=[172,190], B=[277,295], C=[382,400]. In binary mask order from 0 through 7 (A is the lowest bit), the co-factors are
```
47,775,744 ; 7,962,624 ; 15,925,248 ; 2,654,208 ;
15,925,248 ; 2,654,208 ; 5,308,416 ; 884,736.
```
All optimizing lengths are contiguous starting at 173; their upper ends in the same order are 214,213,213,212,212,211,211,210. In particular, the co-factors factor exactly even though the maximizing lengths do not collapse to a single common interval. For independent nonnegative site prices the maximum weighted value is
```
47,775,744 · max(1,z_A/6) · max(1,z_B/3) · max(1,z_C/3).
```
Thus the two late sites just replace one existing factor of three apiece, while the early site replaces a factor of six, regardless of which other sites are selected. Equality at a threshold permits either membership. For a literal replay change `q+(Z&&countQ(Z)?1:0)` to `q | (Z&&countQ(Z)?1<<[172,277,382].indexOf(Z.from):0)` inside the above sweep, and read the return array by mask instead of number of pieces.

This is an exact finite example of a separable marginal tariff after optimizing the rest of the packing. It is restricted to primitive span ≤18; [Riemann's span-21 result](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md) opens a different packing frontier.
