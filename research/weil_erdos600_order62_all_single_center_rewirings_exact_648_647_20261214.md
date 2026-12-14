# Exact order-62 single-center ceiling, with no edit budget

The [651 upper bound at cap one](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) reduces the missing cap-two target to 652. Start with the same labeled 648-edge witness used in the [three-deletion certificate](https://github.com/eliottcassidy2000/math/blob/1edbf714362ecff96e0924098b5ccb6ab9613bda/research/weil_erdos600_648_witness_no_gain_under_three_deletions_20261214.md) and [five-deletion cross-page certificate](https://github.com/eliottcassidy2000/math/blob/eaf8acb849f6e2d6e97f4ac64ff80f63f0ff90aa/research/erdos600_order62_648_cross_page_no_gain_five_deletions_20261214.md). This note fixes a single center but imposes **no limit** on how many spokes may change.

- No replacement of the full neighborhood of any one vertex can gain an edge.
- At eight centers there are exactly eight tied neighborhoods each, including the original. At the other 54 centers the original is the unique optimum, and their next attainable edge count is exactly 647. Thus there are exactly 56 distinct nontrivial one-center moves on the 648 plateau.
- Any one-center move that adds an edge outside the old host has at most 647 edges, and 647 is attained. This is stronger than the five-deletion certificate in this one-center slice only.

Here an edge is outside the old host if its two copies are in the same original fiber or in two fibers not originally adjacent. The eight tied centers, with the pinned labeling below, are 12–15 and 22–25. At each of them no legal replacement can add an outside-host edge at all.

## Remove the hub and keep the marked page state

Let \(v\) be the center, \(Q=G-v\), and \(S\subseteq V(Q)\) be the proposed neighborhood. Graph \(Q\) is fixed, so there is an exact test using its original edges, labeled by their page count in \(Q\):

- Both ends of every zero-page old edge must be in \(S\). These sites are forced.
- Neither pair of endpoints of a two-page edge can be simultaneously in \(S\). These are the conflicts.
- The graph induced on \(S\) by the edges with zero or one page in \(Q\) must have all its degrees in \(\{1,2\}\), since those degrees count the pages of the new spokes.

These conditions are sufficient, not only necessary: every old edge gains precisely one page if both its endpoints are selected, and each new spoke's page count is its degree into the rest of \(S\). Thus isolated support vertices can never be selected. Split the zero/one-page graph into components, enumerate every option in each component, and combine them subject to the two-page conflicts. The largest support component has just 14 vertices. Its connected-component options are local only, while the independent-set test across their union is essential.

The replay's upper bound for branch pruning is the sum of the largest still-available component counts with conflicts ignored. Equality is not pruned, so all optimum neighborhoods are counted without sampling. Cross-page feasibility is tracked independently. The histogram of maximum edge change under the cross-page condition is \(-1\) at eight centers, \(-2\) at four, \(-6\) at eight, \(-8\) at four, \(-9\) at four, \(-10\) at eight, \(-11\) at sixteen, and \(-12\) at two; at eight it is infeasible. Distinct nontrivial tied moves cannot describe the same graph at two centers, since changing only edges incident to both centers would mean changing a single edge, which cannot tie the edge count.

This does not analyze reattachment of two or more centers or other order-62 graphs. Its useful decomposition is that deleting one vertex marks its incident repair by current page count, not by the fiber types of the old mask.

## Standalone exact replay

```js
function witness62(){
 const pair=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pair.push([i,j]);
 function has(u,v){
  if(v<12)return u<6&&v>=6&&u!==v-6;
  if(u<12)return pair[v-12].includes(u%6);
  return pair[u-12].every(x=>!pair[v-12].includes(x));
 }
 const big=new Set([0,1,2,3,6,7,10,11]);let k=0;
 const fibers=Array.from({length:27},(_,v)=>Array.from({length:big.has(v)?3:2},()=>k++));
 const A=Array.from({length:k},()=>new Uint8Array(k));
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let z=j+1;z<27;z++)if(has(i,j)&&has(i,z)&&has(j,z)){
  const F=[i,j,z].map(v=>fibers[v]).sort((a,b)=>b.length-a.length);
  for(let p=0;p<3;p++)for(let q=p+1;q<3;q++)for(let a=0;a<F[p].length;a++)for(let b=0;b<F[q].length;b++){
   if(a===b&&p===0&&F[0].length===3&&(q===1||F[2].length===3))continue;
   A[F[p][a]][F[q][b]]=A[F[q][b]][F[p][a]]=1;
  }
 }
 let pages=[0,0,0];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(A[i][j]){
  let p=0;for(let v=0;v<k;v++)p+=A[i][v]&A[j][v];
  if(p<1||p>2)throw Error("invalid page count");pages[p]++;
 }
 if(k!==62||pages[1]!==48||pages[2]!==600)throw Error("wrong graph");
 return A;
}


function star(A){
const n=A.length, g=Array.from({length:n},()=>new Uint8Array(n)), masks=Array.from({length:n},(_,i)=>1n<<BigInt(i));let edgeTotal=0;
const hist={}, edits={}, table=[];const big=new Set([0,1,2,3,6,7,10,11]),fs=[],pair=[];for(let i=0;i<27;i++)for(let z=0;z<(big.has(i)?3:2);z++)fs.push(i);for(let x=0;x<6;x++)for(let y=x+1;y<6;y++)pair.push([x,y]);function oldPage(u,v){if(u===v)return false;if(u>v)[u,v]=[v,u];return v<12?u<6&&v>=6&&u!==v-6:u<12?pair[v-12].includes(u%6):pair[u-12].every(x=>!pair[v-12].includes(x));}
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){edgeTotal++;for(let k=0;k<n;k++)if(A[i][k]&&A[j][k]){g[i][j]++;g[j][i]++}}
for(let v=0;v<n;v++){
 const P=Array.from({length:n},()=>[]),C=Array(n).fill(0n);let forced=0n,old=0n,cross=0n;for(let u=0;u<n;u++)if(u!==v&&!oldPage(fs[u],fs[v]))cross|=masks[u];
 for(let i=0;i<n;i++)if(i!==v&&A[v][i])old|=masks[i];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i!==v&&j!==v&&A[i][j]){
   const c=g[i][j]-(A[v][i]&A[v][j]);
   if(c===2){C[i]|=masks[j];C[j]|=masks[i]}
   else{P[i].push(j);P[j].push(i);if(c===0)forced|=masks[i]|masks[j];}
 }
 const unseen=new Set(Array.from({length:n},(_,i)=>i).filter(i=>P[i].length));
 const options=[];
 while(unseen.size){
  const L=[unseen.values().next().value];unseen.delete(L[0]);
  for(const i of L)for(const j of P[i])if(unseen.delete(j))L.push(j);
  const mm=L.reduce((x,y)=>x|masks[y],0n),FF=forced&mm;
  const pp=L.map(i=>P[i].reduce((x,j)=>x|1<<L.indexOf(j),0));
  const choice=[];
  for(let S=0;S<(1<<L.length);S++){
   let M=0n,ban=0n,len=0,valid=true;
   for(let z=S;z;z&=z-1){const i=31-Math.clz32(z&-z),d=S&pp[i];if(!d||((d&(d-1))&((d&(d-1))-1))){valid=false;break;}
    M|=masks[L[i]];ban|=C[L[i]];len++;}
   if(valid&&!(M&ban)&&(M&FF)===FF)choice.push({M,ban,len});
  }
  choice.sort((a,b)=>b.len-a.len);options.push(choice);
 }
 options.sort((a,b)=>a.length-b.length);
 const nOld=A[v].reduce((s,x)=>s+x,0);let best=-1,bestNonOld=-1,nodes=0,W=0n,bc=-1,WC=0n,no=0,numberCross=0;
 const upper=Array(options.length+1).fill(0),hasCross=Array(options.length+1).fill(false);for(let i=options.length-1;i>=0;i--){upper[i]=upper[i+1]+options[i][0].len;hasCross[i]=hasCross[i+1]||options[i].some(x=>x.M&cross);}
 function choose(k,len,M,ban){
   nodes++;
   if(k===options.length){if(len>best){best=len;no=0}if(len===best)no++;if(M&cross){if(len>bc){bc=len;WC=M;numberCross=0}if(len===bc)numberCross++;}if(M!==old&&len>bestNonOld){bestNonOld=len;W=M}return;}
   const floor=()=>((M&cross)||hasCross[k])?Math.min(best,bestNonOld,bc):Math.min(best,bestNonOld);if(len+upper[k]<floor())return;
   for(const x of options[k]){
    if(len+x.len+upper[k+1]<floor())break;
    if(x.M&ban)continue;
    choose(k+1,len+x.len,M|x.M,ban|x.ban);
   }
 }
 choose(0,0,0n,0n);
 const gain=best-nOld,alt=bestNonOld-nOld;hist[gain]=(hist[gain]||0)+1;edits[alt]=(edits[alt]||0)+1;
 table.push({v,nOld,best,bestNonOld,bc,no,numberCross,nodes,WC:masks.flatMap((m,i)=>m&WC?[i]:[]),W:masks.flatMap((m,i)=>m&W?[i]:[])});
}
return{edgeTotal,hist,edits,table};
}
const R=star(witness62()), H={};
if(R.edgeTotal!==648||R.hist[0]!==62||R.edits[0]!==8||R.edits[-1]!==54)
  throw Error("wrong star optima");
for(const x of R.table){
 const k=x.bc<0?"none":x.bc-x.nOld;H[k]=(H[k]??0)+1;
 const rich=(x.v>=12&&x.v<=15)||(x.v>=22&&x.v<=25);
 if(x.no!==(rich?8:1)||rich!==(x.bc<0))throw Error("wrong equality neighborhoods");
}
const expected={"none":8,"-1":8,"-2":4,"-6":8,"-8":4,"-9":4,"-10":8,"-11":16,"-12":2};
if(Object.entries(expected).some(([k,v])=>H[k]!==v))throw Error("wrong outside-host histogram");
console.log(H);
```
