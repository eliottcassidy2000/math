# Five single-port seven-rows cannot occur in a 23-lane bank

In the [QR residual routing census](https://github.com/eliottcassidy2000/math/blob/04f54bfe3e46b89c88fc8121f9bbb0526ea6d0cf/research/elliptic-four-erasure-23-single-port-cap-five.md), exactly 224 independent five-row prefixes survive the port-functional relaxation. They do not extend to a bank. Counting the pinned row, a bank would require three more rows.

For each prefix, enumerate every independent outside QR word and all 128 inside masks for a possible next row. Use only necessary constraints: outside weight at least five; total weight six or seven; pairwise named overlap at most min(row weights) minus five; and for each occupied port the new row's parity on the other six inside sites must agree with a surviving value of that port functional on the outside mask. Exclude further single-port seven-rows by the existing five-row cap. On a joint extension, intersect the same domains and maintain outside independence and pairwise overlaps. This retains all genuine extensions, while ignoring some other constraints.

Of the 224 prefixes, **112 have no eligible additional row**. The other 112 admit only weight-seven rows with **two inside sites**; just 16 prefixes admit two additional rows jointly and none admits three. Thus a 23-lane bank contains at most *four* single-port seven-rows relative to any pinned seven-row. This does not exclude smaller such prefixes.

```js
const result=(()=>{
const verdict = (()=>{
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const ext={}; const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;
function dfs(S,W,G,A){
 const n=S.length;st[n]++;
 if(n>max){max=n;witness={S,G};}
 if(n===5){
 const V=[];
 for(let t=1;t<256;t++){const w=pc[D[t]];if(has[t]||w<5||w>7)continue;
  for(let z=0;z<128;z++){
   const nIn=pc[z], wt=w+nIn;
   if(wt<6||wt>7||(w===6&&nIn===1))continue;
   if(S.some(u=>pc[D[u]&D[t]]+((z>>G.findIndex(g=>g.rows.includes(u)))&1)>Math.min(wt,7)-5))continue;
   const T=G.map((g,k)=>g.f.filter(l=>bit(l,t)===((nIn-(z>>k&1))&1)));
   if(T.every(x=>x.length))V.push({t,z,wt,T,w});
  }
 }
 const any=[V.some(x=>x.wt===6),V.some(x=>x.wt===7&&x.w===5),V.some(x=>x.wt===7&&x.w===7)].map(Number).join(",");
 let two=0,three=0, good={};
 function go(i,Q,F,P){
  if(Q.length===3){three++;const k=Q.filter(x=>x.wt===6).length;good[k]=(good[k]??0)+1;return;}
  if(Q.length===2)two++;
  for(let k=i;k<V.length;k++){const a=V[k];if(P.includes(a.t)||Q.some(b=>pc[D[a.t]&D[b.t]]+pc[a.z&b.z]>Math.min(a.wt,b.wt)-5))continue;
   const N=F.map((x,j)=>x.filter(l=>a.T[j].includes(l)));if(N.some(x=>!x.length))continue;go(k+1,[...Q,a],N,P.concat(P.map(x=>x^a.t)));
  }
 }
 go(0,[],G.map(x=>x.f),W);
 const key=[any,+!!two,+!!three,!!good[0],!!good[1],!!good[2]].join(";");
 ext[key]=(ext[key]??0)+1;
 return;
 }
 if(n===8)return;
 for(let j=0;j<A.length;j++){
  const t=A[j];if(has[t])continue;
  const B=W.map(x=>x^t),N=A.slice(j+1).filter(u=>pc[D[u]&D[t]]<=2);
  for(let i=0;i<=Math.min(G.length,6);i++){
   let same=i<G.length;
   if(same&&(G[i].rows.length>=2||G[i].rows.some(u=>pc[D[u]&D[t]]>1)))continue;
   let NG=G.map((g,k)=>({rows:k===i?[...g.rows,t]:g.rows,f:g.f.filter(l=>bit(l,t)===+(k!==i))}));
   if(!same)NG.push({rows:[t],f:L.get(t).filter(l=>S.every(u=>bit(l,u)))});
   else NG[i].f=NG[i].f.filter(l=>L.get(t).includes(l));
   if(NG.some(g=>!g.f.length))continue;
   for(let x of B)has[x]=1;
   dfs([...S,t],[...W,...B],NG,N);
   for(let x of B)has[x]=0;
  }
 }
}
dfs([],[0],[],C);return {ext,st,max,witness};
})();
return verdict;
})();
if(JSON.stringify(result.ext)!=="{\"0,0,0;0;0;false;false;false\":112,\"0,1,0;0;0;false;false;false\":96,\"0,1,0;1;0;false;false;false\":16}")throw Error("census");
console.log(result.ext);
```
