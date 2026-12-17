# At the third 13-adic digit, one quadrilateral creates all secondary ties

On the named sixteen-edge 5+1 support, preserve all real arrow signs, exact runner scores and the first a ternary digits, with a≥8. Minimize the peak bracket; among minimizers minimize total absolute correction. The [one-digit census](https://github.com/eliottcassidy2000/math/blob/39f71dd5a13174a33097098eb63953ad0d51b83c/research/cyclic-thirteen-zero-reversal-minimum-height-fiber-and-secondary-cost.md) found this secondary optimum unique. Extending [Weil's explicit cut formula](https://github.com/eliottcassidy2000/math/blob/a1a737093cabeee640e3815251b2006b1b862aa6/research/cyclic-thirteen-signed-theta-second-thirteen-digit-height.md):

* At precision 13² all **156** phases still have a unique secondary optimum, although 56 have several minimum-peak corrections.
* At precision 13³, exactly **17 of 2,028** phases have two secondary optima, and every other phase has one. The two differ by one signed circulation around the same quadrilateral 0–4–12–8–0. Its two forward and two reversed edge increments have magnitude 13³·3^a in correction units, so the total cost is unchanged. The two minimizers do not differ in either prescribed p-adic read.
* Every one of those seventeen phases has precisely three peak minimizers; the third costs an additional 2·13³·3^a in total correction.

The seventeen phases modulo 2,028 are `385, 410, 412, 527, 538, 751, 992, 1016, 1058, 1203, 1269, 1277, 1408, 1443, 1769, 1866, 1896`. These are phase counts on one named support, not a theorem about all sign-preserving repairs.

## Exact enumeration in seven coordinates

The source cut formula computes each peak `H=(u·3^a+v)/40`. Retain its representative numerators n_e and put M=40·13^b. The finite integer circulation register y obeys the original fixed residues mod M. For a≥8 the bound at this peak allows y≤u (at an edge of offset `40+n_e` larger than v, the permission y=u is removed). The lower bound is the first nonnegative residue, excluding zero if n_e<0. All intervals are fixed within a phase. The secondary cost compares sum y because all arrow corrections are nonnegative.

Take a spanning tree of the fixed connected graph: sixteen edges and ten active vertices leave seven independent chord coordinates. Assign each chord one of its allowed residue lifts. Leaf elimination then fixes the tree values uniquely from balance, and exact checks against the intervals and residues retain precisely the feasible circulations. This is a cycle-basis enumeration, not a product of independently allowed edge values. For each phase count peak solutions and the multiplicity at the lowest total. The tie differences below are computed from the actual solutions, not inferred from degree counts.

## Replay

```js
const r=(()=>{
const E=[[4,0,-60],[0,8,-135],[0,9,-30],[10,0,-105],[1,4,-24],[6,1,-24],[8,2,-180],[2,10,-60],[2,11,-120],[6,4,-72],[4,12,-36],[12,6,-96],[12,8,-45],[11,9,-120],[9,12,-150],[12,10,-45]];
const vs=[...new Set(E.flatMap(x=>x.slice(0,2)))], V=new Map(vs.map((x,i)=>[x,i]));
const cuts=[];
for(let z=1;z<(1<<V.size)-1;z++){
 const I=[],O=[];
 E.forEach(([i,j],e)=>{let x=z>>V.get(i)&1,y=z>>V.get(j)&1;
  if(x&&!y)O.push(e); if(y&&!x)I.push(e);});
 cuts.push([I,O]);
}
const mod=(x,m)=>(x%m+m)%m;
function solve(b){
 const M=40*13**b,P=12*13**(b-1); let u=1;const ans=[];
 for(let a=0;a<P;a++){
  const r=E.map(x=>mod(-x[2]*u,M)), L=r.map((v,e)=>v+M*(v===0&&E[e][2]<0));
  const D=cuts.map(([I,O])=>I.reduce((s,e)=>s+L[e],0)-O.reduce((s,e)=>s+r[e],0));
  let h=Infinity;
  for(const z of new Set(r)){
   let k=0;
   for(let e=0;e<E.length;e++)k=Math.max(k,Math.ceil((L[e]-r[e])/M)+(r[e]>z));
   for(let i=0;i<cuts.length;i++){
    const O=cuts[i][1]; if(!O.length){if(D[i]>0)k=Infinity;continue;}
    k=Math.max(k,Math.ceil((D[i]+M*O.filter(e=>r[e]>z).length)/(M*O.length)));
   }
   h=Math.min(h,M*k+z);
  }
  const U=r.map(v=>v+M*Math.floor((h-v)/M));
  const v=[...new Set(E.map(e=>40+e[2]))].sort((x,y)=>x-y).find(v=>{
   const T=U.map((x,e)=>x-(x===h&&40+E[e][2]>v?M:0));
   return L.every((x,e)=>x<=T[e])&&cuts.every(([I,O])=>I.reduce((s,e)=>s+L[e],0)<=O.reduce((s,e)=>s+T[e],0));
  });
  if(v===undefined)throw Error("no intercept");
  ans.push([h,v]);u=mod(u*((2*M+1)/3),M);
 }
 return ans;
}
if(solve(1).map(x=>x[0]).join()!=="180,60,710,410,830,912,824,448,710,512,830,540")throw Error("first-digit mismatch");
const B=solve(2);
if(B.map(x=>x[0]).join()!=="180,60,9030,9770,12270,10850,8624,11888,12976,8832,16430,14490,9465,15130,16310,14450,7070,11370,10550,7208,6430,13410,11230,15010,10060,9930,16830,19130,15390,9675,15230,14090,8340,11330,7104,15530,14190,9395,10590,8555,10190,7672,9020,15650,8296,9250,10460,16050,11536,8900,11110,8500,11750,6170,11070,10450,10940,13930,15910,10420,10030,14610,11630,12890,7860,11312,15750,8768,5176,7460,10710,10330,14710,9940,12150,6648,8976,9752,5504,4088,9030,9770,12270,10850,9976,10970,12670,8730,16430,14490,9465,15130,16310,14450,10744,11370,10550,9912,10064,13410,13136,15010,11224,9930,16830,19130,15390,9675,15230,14090,8504,11330,6030,15530,14190,10328,10590,8555,10190,11728,9020,15650,7470,9250,10536,16050,6420,8900,11110,10392,11750,10168,11070,10450,12144,13930,15910,10420,10030,14610,11630,12890,12304,9380,15750,11472,10584,10288,10710,10330,14710,9940,12150,4860,1620,540")throw Error("second-digit table mismatch");
if(B[27].join()!=="19130,-110"||B[105].join()!=="19130,-110"||B[1].join()!=="60,-140")throw Error("extrema");

const par=vs.map((_,i)=>i), root=i=>par[i]===i?i:root(par[i]);const tree=[],chords=[];
E.forEach(([i,j],e)=>{const a=root(V.get(i)),b=root(V.get(j));if(a===b)chords.push(e);else{tree.push(e);par[a]=b;}});
const incident=vs.map(()=>[]);for(const e of tree)for(const i of E[e].slice(0,2))incident[V.get(i)].push(e);
const order=[];
function orient(i,prev){for(const e of incident[i])if(e!==prev){const [a,b]=E[e],u=V.get(a)===i?V.get(b):V.get(a);orient(u,e);order.push([u,i,e,V.get(a)===u?1:-1]);}}
orient(0,-1);
if(order.length!==tree.length||chords.length!==7)throw Error('marked cycle rank');
function count(b,T){
 const M=40*13**b, P=T.length, levels=[],div=vs.map(()=>0),y=E.map(()=>0);
 let u=1;
 for(let phase=0;phase<P;phase++){
  const [h,v]=T[phase],r=E.map(x=>mod(-x[2]*u,M));
  const L=r.map((x,i)=>x+M*(x===0&&E[i][2]<0)),U=r.map((x,i)=>x+M*Math.floor((h-Number(40+E[i][2]>v)-x)/M));
  let t=0, hist={},min=Infinity,winners=[];const place=(e,x,sg)=>{const [i,j]=E[e];div[V.get(i)]+=sg*x;div[V.get(j)]-=sg*x;};
  function go(k){
   if(k===chords.length){
    const d=div.slice();
    for(const [i,j,e,sg] of order){
     const x=-sg*d[i];if(x<L[e]||x>U[e]||mod(x,M)!==r[e])return;
     y[e]=x;d[j]+=d[i];d[i]=0;
    }
    if(d[0])throw Error('unbalanced');
    const sum=y.reduce((a,b)=>a+b);hist[sum]=(hist[sum]??0)+1;t++;if(sum<min){min=sum;winners=[];}if(sum===min)winners.push(y.slice());return;
   }
   const e=chords[k];for(let x=L[e];x<=U[e];x+=M){y[e]=x;place(e,x,1);go(k+1);place(e,x,-1);}
  }
  go(0);if(!t)throw Error('optimal bound has no witness');
  let S=Object.keys(hist).map(Number).sort((a,b)=>a-b);
  levels.push([phase,t,hist[S[0]],S[1]===undefined?0:(S[1]-S[0])/M,h,v,S[0],winners.length===2 ? E.flatMap(([i,j],k)=>winners[0][k]===winners[1][k]?[]:[[i,j,(winners[1][k]-winners[0][k])/M]]) : []]);
  u=mod(u*((2*M+1)/3),M);
 }
 return levels;
}
const check=count(1,solve(1)), out=count(2,B);
return {check,out,third:count(3,solve(3))};
})();
const multi=r.out.filter(x=>x[1]>1),ties=r.third.filter(x=>x[2]>1);
const cyc="[[4,0,-1],[0,8,-1],[4,12,1],[12,8,1]]";
if(multi.length!==56 || r.out.some(x=>x[2]!==1) ||
   ties.length!==17 || ties.some(x=>x[1]!==3 || x[2]!==2 || x[3]!==2 || JSON.stringify(x[7])!==cyc))
 throw Error("second- and third-digit optimizer counts");
console.log(ties.map(x=>x[0]));
```
