# Releasing both 7708 rows needs one extra replacement to shrink the quarter-phase crop

At the two original T=1 boards, start with the [two-row replacement](https://github.com/eliottcassidy2000/math/blob/d38e5d87ab78bf31be6e60a1422495bc399c161f/research/collatz-quarter-phase-fourteen-two-row-replacement.md). Make both phase-7708 rows free along with the two replacements (the rows originally at 6768 and 8256). With the other ten physical cells fixed, the exact radius is **still 12,454,183 plus / 12,439,265 minus**. This extends the [three-row no-improvement result](https://github.com/eliottcassidy2000/math/blob/57f70303ca43ec1d76f1d0b0d601735570c80a01/research/collatz-quarter-phase-third-replacement-still-forces-7708.md).

If one of those ten remaining cells may move too, the exact radius in this five-replacement family drops to **12,433,727 plus / 12,438,412 minus**. On either rail, one can release any one of the three phase-7316 cells, or instead release phase 3864. None of the other six anchors works at the improved crop. These are sharp with the indicated physical anchors, not sharp over arbitrary 14-product boards. In particular, releasing both phase-7708 cells does not mean that the returned bank uses no phase-7708 product.

## Exact search and certificate

Group products in [1,R²] by the endpoints at multiples of the twenty candidate orders. Each interval has constant quotient parity word. A single complemented word gives the same pair separations, so the search merges complements. Subtract the pinned contributions and retain only positive pair debts. Before factoring, enumerate replacement words on this debt list. Nine within-scale pairs (all except scale 5) admit at most two covered debts per row, checked by sweeping every endpoint. Thus a partial tuple below the remaining charge budget cannot succeed. If a pair's remaining debt equals the number of remaining picks, every subsequent row must cover it. Otherwise branching on a remaining debt and selecting a row that pays it is exhaustive up to reordering. A completed tuple is checked for enough *distinct products*, not just cells. Product supply comes from scanning x to √H inside each chosen interval [L,H] and taking x≤y≤R with ceil(L/x)≤y≤floor(H/x); pinned products do not count again. This defers factoring until the pair-debt constraints have a whole tuple.

Only the two adjacent integer radii are needed for each sharp bound, by monotonicity. The replay independently checks the actual parity distances for all 190 pairs and ensures fourteen distinct products. See the related [forced product strip quota](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md) for the distinction between pricing a strip and owning its factorable products; this is not a proof about Collatz descent.

```js
const bases=[[297,[3289084279593,3690192118569,1684652923689,2486868601641,1885206843177,2887976440617,2085760762665,2587145561385,1183268124969,1283545084713],[[7316,146725247496819,146725247497527,3,12180830,[[12045587,12180830],[12067001,12159214],[12072426,12153750]]],[7488,150174774912084,150174774912708,2,12289359,[[12219903,12289359],[12233767,12275432]]],[7544,151297876861329,151297876861821,1,12311199,[[12289451,12311199]]],[7708,154586961140871,154586961141435,2,12454183,[[12412453,12454183],[12432874,12433727]]],[3612,72440075718780,72440075719116,1,8552722,[[8469827,8552722]]],[7224,144880151437560,144880151438232,1,12039684,[[12033551,12039684]]],[3864,77494034489949,77494034490201,1,8890397,[[8716600,8890397]]],[2392,47972497541397,47972497541553,1,6951334,[[6901193,6951334]]]],[[11134367,11153125],[10820892,11150027]]],[1227,[3288155610315,3689150196939,1684177263819,2486166437067,1884674557131,2887161023691,2085171850443,2586415083723,1182934030539,1283182677195],[[7316,146683819786953,146683819787661,3,12151788,[[12070966,12151788],[12087516,12135150],[12100969,12121659]]],[7488,150132373231932,150132373232556,2,12272584,[[12233151,12272584],[12244478,12261231]]],[7544,151255158074499,151255158074991,1,12327715,[[12269521,12327715]]],[7708,154543313684805,154543313685369,2,12439265,[[12423830,12439265],[12424682,12438412]]],[3612,72419622344244,72419622344580,1,8511019,[[8508925,8511019]]],[7224,144839244688488,144839244689160,1,12063674,[[12006230,12063674]]],[3864,77472154135719,77472154135971,1,8849656,[[8754256,8849656]]],[2392,47958952560207,47958952560363,1,6945223,[[6905315,6945223]]]],[[11135891,11148450],[10824920,11142731]]]];
function solve(base,R,left,drop=-1){
 const [rail,A,windows]=base,W=A.concat(A.map(x=>x+12)),pinned=windows.flatMap(w=>w[0]===7708?(left===3?[w[5].slice().sort((a,b)=>Math.max(...a)-Math.max(...b))[0]]:[]):w[5]).filter((_,i)=>i!==drop);
 if(pinned.some(x=>Math.max(...x)>R))return null;
 const p0=new Set(pinned.map(([x,y])=>x*y)),shape=P=>W.reduce((s,d,i)=>s+((Math.floor(P/d)&1)<<i),0);
 const pairs=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){const d=Math.max(0,3-pinned.reduce((s,[x,y])=>{const z=shape(x*y);return s+(((z>>i)^(z>>j))&1)},0));if(d)pairs.push([i,j,d]);}
 if(pairs.some(p=>p[2]>left))return null;
 const boundary=[1,R*R+1];for(const d of W)for(let P=d;P<=R*R;P+=d)boundary.push(P);boundary.sort((a,b)=>a-b);
 const intervals=new Map();
 for(let i=0;i+1<boundary.length;i++)if(boundary[i]<boundary[i+1]){
  let l=boundary[i],h=boundary[i+1]-1,s=shape(l); s=Math.min(s,s^1048575);
  if(!intervals.has(s))intervals.set(s,[]);intervals.get(s).push([l,h]);
 }
 const menu=[];
 const mandatory=need0();
 function need0(){return pairs.filter(x=>x[0]-x[1]===10&&x[1]!==5).reduce((a,x)=>a+x[2],0);}
 for(const [s,blocks] of intervals){
  const bits=pairs.map(([i,j])=>((s>>i)^(s>>j))&1);
  const charge=pairs.reduce((z,[i,j],h)=>z+((i-j===10&&j!==5)?bits[h]:0),0);
  if(charge<mandatory-2*(left-1))continue;

  menu.push({s,bits,blocks,stock:null,used:0,charge});
 }
 function physical(r){
  if(r.stock)return r.stock;
  const stock=r.stock=[],seen=new Set(p0);
  outer:for(const [l,h] of r.blocks)for(let x=Math.max(1,Math.ceil(l/R));x<=Math.min(R,Math.floor(Math.sqrt(h)));x++){
    for(let y=Math.max(x,Math.ceil(l/x)),hi=Math.min(R,Math.floor(h/x));y<=hi;y++){
      const P=x*y;if(P<l||P>h||seen.has(P))continue;
      seen.add(P);stock.push([x,y]);if(stock.length===left)break outer;
    }
  }return stock;
 }
 const list=pairs.map((_,i)=>menu.filter(r=>r.bits[i])),need=pairs.map(x=>x[2]),out=[];
 function dfs(k,charge=0){
  if(charge+2*k<mandatory)return false;
  if(!k){if(!need.every(x=>x<=0))return false; const t=new Map();for(const r of out)t.set(r,(t.get(r)??0)+1);return [...t].every(([r,n])=>physical(r).length>=n);}
  const force=[],opts=[];for(let i=0;i<need.length;i++)if(need[i]>0){if(need[i]===k)force.push(i);opts.push(i);}
  if(!opts.length){for(const r of menu)if(r.used<left){out.push(r);r.used++;if(dfs(k-1,charge+r.charge))return true;--r.used;out.pop()}return false;}
  const at=(force.length?force:opts).reduce((a,b)=>list[a].length<=list[b].length?a:b);
  for(const r of list[at]){
   if(r.used===left||force.some(i=>!r.bits[i]))continue;
   out.push(r);r.used++;for(let i=0;i<need.length;i++)need[i]-=r.bits[i];
   if(dfs(k-1,charge+r.charge))return true;
   for(let i=0;i<need.length;i++)need[i]+=r.bits[i];--r.used;out.pop();
  }
  return false;
 }
 if(!dfs(left))return null;for(const r of out)r.used=0;return {pinned,out:out.map(r=>r.stock[r.used++]),menu:menu.length,deficits:need.length};
}
for(const base of bases){
 const [rail,V]=base,D=V.concat(V.map(x=>x+12)),old=rail===297?12454183:12439265,best=rail===297?12433727:12438412;
 const bit=(P,d)=>(P%d)&1;
 function verify(R,row){
   if(!row)throw Error('no certificate');
   const a=row.pinned.concat(row.out),P=a.map(([x,y])=>x*y);
   if(a.length!==14||new Set(P).size!==14||a.some(z=>z.some(t=>!Number.isInteger(t)||t<1||t>R)))throw Error('not physical');
   for(let i=0;i<20;i++)for(let j=0;j<i;j++)
     if(P.reduce((z,p)=>z+(bit(p,D[i])^bit(p,D[j])),0)<3)throw Error('distance');
 }
 // The cutoff sweep justifies the two-charge pruning at every smaller radius.
 for(const d of D)for(let P=d;P<=old*old;P+=d){
   const z=V.reduce((a,v,i)=>a+(i===5?0:((Math.floor(P/v)^Math.floor(P/(v+12)))&1)),0);
   if(z>2)throw Error('charge');
 }
 if(solve(base,old-1,4))throw Error('four cheaper');
 verify(old,solve(base,old,4));
 for(let d=0;d<10;d++){
   if(solve(base,best-1,5,d))throw Error('five cheaper');
   const x=solve(base,best,5,d);
   if(Boolean(x)!==[0,1,2,8].includes(d))throw Error('wrong anchor availability');
   if(x)verify(best,x);
 }
}
```
