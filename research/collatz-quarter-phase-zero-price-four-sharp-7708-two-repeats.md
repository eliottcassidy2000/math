# Zero price-four quarter-phase banks: two repeats lower the sharp phase cap to 7708

In the **zero-price-four full-strip phase menu** of the [one-repeat Pell bank](https://github.com/eliottcassidy2000/math/blob/03a141aec58ab23301ca26ce1a83961062ba4018/research/collatz-quarter-phase-zero-price-four-original-pell-bank.md), the first possible largest phase with any number of repeats is **7708**, versus 8064 with only one repeat. Two repeats suffice. Moving below 8064 from that named one-repeat bank costs at least **three phase replacements**, even if further repeats are allowed. The lower bound is within this full-strip menu, not a smaller-square radius claim or a prohibition on non-full-strip decoders.

One minimizer keeps the repeat at 7708, removes 5828, 6136 and 8064, and inserts 4032, 4888 and a second 7316:
```
2392,3612,3776,4032,4888,5704,6192,7224,7316,7316,7488,7544,7708,7708
```
Both original rails at T=1 have **fourteen distinct physical products** with these words. Keep one center product at each phase, and use the extra factors below, with c the shift from the product center yN/4:

| Rail | Phase 7316: c and factors | Phase 7708: c and factors |
|---|---|---|
| Plus | +445: 12,072,426 × 12,153,750 | +433: 12,432,874 × 12,433,727 |
| Minus | −25: 12,105,450 × 12,117,172 | −291: 12,424,682 × 12,438,412 |

These particular shifts remain in the full-strip readout intervals on their rails as T grows; the two factorizations on either rail are **not** claimed to propagate jointly to infinitely many T. The quadratic [cross-rail field separation](https://github.com/eliottcassidy2000/math/blob/fc74c3cceea361829f88c0fb28650a2497104451/research/collatz-quarter-phase-no-shared-quadratic-splitting-field.md) is separate from this finite seed.

## Exhaustion

In the full-strip menu the nine-pair cut forces each within-scale distance to be exactly three, so every one of the ten local clip counts must be three and each chosen word has price three. The only eligible scale-zero phases are 7544 and 7708. The four possible allocations of its three reads are (3,0),(2,1),(1,2),(0,3), respectively. After pinning those reads, take an unsatisfied coordinate, exhaust its remaining quota using a multiset of available phases, and retire every phase touching it. This enumerates every allowed bank without interchanging repeat owners. Every candidate's remaining cross-scale distances are then checked.

At cap 7707 all four allocations fail. At cap 7708 they give 0,14,55,1 banks without a repeat limit, and 0,3,10,0 banks with at most two repeats. At most one repeat fails below 8064. To compare against the previous bank, subtract the multiset intersection size from 14; scanning cap 8063 gives a minimum of three. All literal T=1 products in the displayed bank are then checked directly against the original quotient words and all 190 pair distances.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const Y=[7708,7708,7544,5828,5704,7316,2392,6136,7488,3776,8064,6192,3612,7224];
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
function row(y){
 return a.reduce((s,b,i)=>{const q=Math.floor(y/b)&1;return s|(q<<i)|((q^Number(y%b===0))<<(i+10));},0);
}
function ok(rows){
 const M=Array.from({length:20},(_,i)=>rows.reduce((s,x,j)=>s|((x>>i&1)<<j),0));
 return M.every((x,i)=>M.slice(0,i).every(y=>pop(x^y)>=3));
}
function enumerate(cap,Y0){
 const R=[];
 for(let y=1;y<=cap;y++){
  const I=a.flatMap((b,i)=>y%b===0?[i]:[]);
  if(I.reduce((s,i)=>s+w[i],0)===3)R.push({y,I});
 }
 const by=a.map((_,i)=>R.flatMap((x,j)=>x.I.includes(i)?[j]:[]));
 const i=R.findIndex(x=>x.y===Y0),j=R.findIndex(x=>x.y===(Y0===7544?7708:7544));
 if(i<0||j<0)return [0,0];
 const use=[i,i,j],need=a.map(()=>3);for(const k of use)for(const v of R[k].I)need[v]--;
 let objects=0,words=0;
 function go(excluded,N){
  if(N.every(x=>!x)){objects++;if(use.length!==14)throw Error("rows");words+=Number(ok(use.map(j=>row(R[j].y))));return;}
  let v=-1,J=[],best=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const L=by[i].filter(j=>!excluded.has(j)&&R[j].I.every(k=>N[k]>0));
   if(L.length<N[i])return;
   if(L.length**N[i]<best){v=i;J=L;best=L.length**N[i];}
  }
  const stop=new Set([...excluded,...by[v]]);
  function choose(k,q,n){
   if(!q){go(stop,n);return;}
   for(let i=k;i<=J.length-q;i++)if(R[J[i]].I.every(j=>n[j]>0)){
    const u=n.slice();R[J[i]].I.forEach(j=>u[j]--);use.push(J[i]);choose(i+1,q-1,u);use.pop();}
  }
  choose(0,N[v],N);
 }
 go(new Set([i,j]),need);return [objects,words];
}

function multi(cap,pre,dupmax){
 const R=[];
 for(let y=1;y<=cap;y++){
  const I=a.flatMap((b,i)=>y%b===0?[i]:[]);
  if(I.reduce((s,i)=>s+w[i],0)===3)R.push({y,I,z:row(y)});
 }
 const by=a.map((_,i)=>R.flatMap((x,j)=>x.I.includes(i)?[j]:[]));
 const initial=pre.map(y=>R.findIndex(x=>x.y===y));if(initial.includes(-1))return [];
 const need=a.map(()=>3);for(const k of initial)for(const i of R[k].I)if(--need[i]<0)return [];
 const use=initial.slice(),found=[];
 function go(ex,N,d){
  if(N.every(x=>x===0)){if(ok(use.map(j=>R[j].z)))found.push(use.map(j=>R[j].y).sort((a,b)=>a-b));return;}
  let v=-1,J=[],best=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const L=by[i].filter(j=>!ex.has(j)&&R[j].I.every(k=>N[k]>0));
   if(!L.length)return;
   if(L.length**N[i]<best){v=i;J=L;best=L.length**N[i];}
  }
  const stop=new Set([...ex,...by[v]]);
  function choose(k,q,n,d,last){
   if(!q){go(stop,n,d);return;}
   for(let i=k;i<J.length;i++)if(R[J[i]].I.every(j=>n[j]>0)){
    const diff=+(i===last);if(d+diff>dupmax)continue;
    else {const u=n.slice();R[J[i]].I.forEach(j=>u[j]--);use.push(J[i]);choose(i,q-1,u,d+diff,i);use.pop();}
   }
  }
  choose(0,N[v],N,d,-1);
 }
 go(new Set(initial),need,initial.length-new Set(initial).size);
 return found;
}

const P0=[[7544,7544,7544],[7544,7544,7708],[7544,7708,7708],[7708,7708,7708]];
const tally=(cap,lim)=>P0.map(p=>multi(cap,p,lim).length).join();
if(tally(7707,14)!=="0,0,0,0"||tally(7708,14)!=="0,14,55,1"||tally(7708,2)!=="0,3,10,0"||tally(8063,1)!=="0,0,0,0")throw Error("phase census");
const parallel=multi(8063,P0[2],2).concat(multi(8063,P0[1],2));
const dist=(x,y)=>14-[...new Set(x)].reduce((s,z)=>s+Math.min(x.filter(r=>r===z).length,y.filter(r=>r===z).length),0);
for(const cap of [7708,8063])if(Math.min(...P0.flatMap(pre=>multi(cap,pre,14)).map(q=>dist(Y,q)))!==3)throw Error("replacement count");
const P=[2392,3612,3776,4032,4888,5704,6192,7224,7316,7316,7488,7544,7708,7708];
if(!parallel.some(q=>q.join()===P.join())||dist(Y,P)!==3)throw Error("bank");
const mod=(v,d)=>(v%d+d)%d;
for(const [r,j,off] of [[297n,4915n,[[445n,12072426n,12153750n],[433n,12432874n,12433727n]]],[1227n,1229n,[[-25n,12105450n,12117172n],[-291n,12424682n,12438412n]]]]){
 const V=6145n,U=6144n*2124n+j,N=U*V,cap=U>2124n*(V+1n)?U:2124n*(V+1n);
 const mm=a.map(x=>{const z=BigInt(x);return (z*N-mod(z*j-4n*r,6144n))/4n;});
 const vals=P.map((y,i)=>{
  const z=BigInt(y/4)*N;const special=i===9?off[0]:i===13?off[1]:null;
  if(!special)return z;
  const [c,x,f]=special;if(x*f!==z+c||x>cap||f>cap)throw Error("factors");
  return z+c;
 });
 const rows=vals.map(v=>[...mm,...mm.map(x=>x+12n)].reduce((n,z,i)=>n|(Number(v/z%2n)<<i),0));
 if(new Set(vals).size!==14||!ok(rows)||rows.join()!==P.map(row).join())throw Error("literal bank");
}
console.log("Sharp phase cap 7708; two-repeat banks and both physical seeds verified.");

```
