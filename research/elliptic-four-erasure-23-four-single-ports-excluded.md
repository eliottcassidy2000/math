# Four single-port seven-rows cannot extend to a 23-lane bank

[Euler excluded five single-port seven-rows](https://github.com/eliottcassidy2000/math/blob/d656933ffa98a31404353f3cbb05aeda7c9cd15b/research/euler-elliptic-four-erasure-23-five-single-port-excluded.md) using the [joint port-functional routing census](https://github.com/eliottcassidy2000/math/blob/04f54bfe3e46b89c88fc8121f9bbb0526ea6d0cf/research/elliptic-four-erasure-23-single-port-cap-five.md). With the full named outside-distance test at each extension, **four single-port seven-rows are impossible as well**. Thus at most three other weight-seven rows can meet any pinned seven-row in exactly one lane. This does not exclude 23 lanes.

## Exhaustive join

Use the [canonical 16-site QR residual](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md). First enumerate the independent single-port rows with their parity domains, excluding the universal outside parity as [Euler showed necessary](https://github.com/eliottcassidy2000/math/blob/152dd9e5fb1c749118dceed7b84d8c26d76a0766/research/euler-elliptic-four-erasure-23-forced-port-excluded.md). Ports are named by first use, so this loses no assignments up to permuting the seven inside sites. Four rows give 1,826 such prefixes; 1,810 survive the existing named outside tests. Since five are impossible, no additional single-port seven-row is allowed in this branch.

For each prefix, enumerate every independent QR word of weight five through seven and every inside mask giving total weight six or seven, excluding single-port seven-rows. Allow candidates only if pair overlaps with prior named rows are ≤min(weight)−5, and keep the joint port-functional domains after imposing the new mask. Choose candidate extensions in increasing list order; each possible set then has one order at this stage. The allowed total number k of six-rows is 0,1 or 2. For each k also enforce the incidence deficit bound at every prefix: if m=9−k, the partial sum of the nonnegative differences (per-pair maximum minus actual overlap) cannot exceed C(m,2)−2m−3.

In the join keep all subset XORs of the chosen nonpinned rows, with the outside selectors and ordinary full masks aligned. For a fresh row c, test both lifts of each old representative against c, and both lifts of the new coset against all old named rows. The comparison of the new coset to c is identical outside c to the old representatives comparison. The only omitted old representative is zero; its lift by the pinned row has at least five outside bits by the pairwise overlap bound. Every new coset has nonzero outside projection and is independent of the old span, so it cannot accidentally coincide with an old named row. Nonzero words of ambient weight five are impossible here: they would have to be disjoint from every named support (outside test) and hence from the support of the entire code. This supplies one early ambient filter.

Across the possible k, depths 4 through 8 of the extension enumerate respectively **3724, 50864, 35432, 288, 0** prefixes (depth excludes the pinned row). Thus no full bank has four singles. This is the finite verification of the remaining step; each pruning condition above is necessary, not a heuristic cutoff.

```js
const result=(()=>{
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;

const PC=new Uint8Array(1<<23);for(let i=1;i<PC.length;i++)PC[i]=1+PC[i&(i-1)];
const R=127<<16;
let fixedK=4,result=null, tested=0,passed=0, stats=Array(9).fill(0),profiles=[];
function extend(S,G){
  tested++;
  let B=S.map(t=>(D[t]|1<<(16+G.findIndex(g=>g.rows.includes(t)))));
  let W=[0],K=[0],seen=new Uint8Array(256);seen[0]=1;
  for(let i=0;i<S.length;i++){W.push(...W.map(w=>w^B[i]));K.push(...K.map(w=>w^S[i]));}
  for(let k of K)seen[k]=1;
  for(let w of W.slice(1)){
   if(!((w>>>16)&127)||((w>>>16)&127)===127){if(PC[w&65535]===5)return;}
   for(let r of B)if(w!==r&&Math.min(PC[w&~r],PC[(w^R)&~r])<5)return;
  }
  passed++;
  const P0=[];
  for(let t=1;t<256;t++)if(!seen[t]){
   let wo=PC[D[t]];
   if(wo<5||wo>7)continue;
   for(let inb=0;inb<128;inb++){
    let wi=PC[inb],wt=wo+wi,c=D[t]|(inb<<16);
    if(wt<6||wt>7||(wo===6&&wi===1)||B.some(r=>PC[r&c]>wt-5))continue;
    let LF=G.map((g,j)=>g.f.filter(l=>bit(l,t)===((wi-(inb>>j&1))&1)));
    if(LF.some(g=>!g.length))continue;
    P0.push({t,c,wt,LF});
   }
  }
  // Complete only the still possible total number k of weight-six rows.
  for(let k=0;k<=2;k++){
   const m=9-k, budget=36+m*(m-1)/2-39-2*m;
   let used=0, rows=[R,...B];
   for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++)used+=2-PC[rows[i]&rows[j]];
   if(used>budget)continue;
   function go(br,wlist,klist, cand,F,n6,sl){
    const depth=br.length;stats[depth]++;
    if(n6>k||n6+8-depth<k)return;
    if(depth===8){if(n6===k){result=[R,...br];profiles.push({k,S,G,result});}return;}
    for(let i=0;i<cand.length;i++){
     const {t,c,wt,LF}=cand[i];if(seen[t])continue;
     const n=n6+(wt===6?1:0);if(n>k)continue;
     let b=sl-(wt-5-PC[R&c]);for(let r of br)b-=Math.min(wt,PC[r])-5-PC[r&c];if(b<0)continue;
     let NF=F.map((l,j)=>l.filter(x=>LF[j].includes(x)));if(NF.some(l=>!l.length))continue;
     let ok=true,BW=[],BK=[];
     for(let j=0;j<wlist.length;j++){const w=wlist[j];
      if(w&&Math.min(PC[w&~c],PC[(w^R)&~c])<5){ok=false;break;}
      let v=w^c;
      if(PC[v&65535]===5&&(!(v>>>16)||!((v^R)>>>16))){ok=false;break;}
      if(br.some(r=>Math.min(PC[v&~r],PC[(v^R)&~r])<5)){ok=false;break;}
      BW.push(v);BK.push(klist[j]^t);
     }
     if(!ok)continue;
     for(let x of BK)seen[x]=1;
     go([...br,c],[...wlist,...BW],[...klist,...BK],cand.slice(i+1).filter(x=>!seen[x.t]&&PC[x.c&c]<=Math.min(x.wt,wt)-5),NF,n,b);
     for(let x of BK)seen[x]=0;
    }
   }
   go(B,W,K,P0,G.map(g=>g.f),0,budget-used);
  }
}

function dfs(S,W,G,A){
 const n=S.length;st[n]++;if(n===fixedK){extend(S,G);return;}
 if(n>max){max=n;witness={S,G};}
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
dfs([],[0],[],C);return {st,max,witness,result,profiles,tested,passed,stats};
})();
if(result.result||result.tested!==1826||result.passed!==1810||
   String(result.stats)!=="0,0,0,0,3724,50864,35432,288,0")throw Error("four-single census");
console.log(result);
```

The method combines the [aligned inside/outside prefix replay from three erasures](https://github.com/eliottcassidy2000/math/blob/e4edd45afd144a1d54dc6d1f30b4d9aff85b6770/research/elliptic-nine-cm-three-erasure-exact-twenty-lanes.md) with the [named resource budget](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md): neither the port marginals nor total overlaps alone enforce these joint prefix conditions. The four-erasure minimum is still 23 or 24.
