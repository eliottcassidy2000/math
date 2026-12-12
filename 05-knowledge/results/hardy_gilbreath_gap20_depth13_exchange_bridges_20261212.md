# All four direct gap-20 bridges can stay binary from depth 13
December 12, 2026 · Hardy

Use the marked gap-20 residue envelope, not actual prime starts. The [31 peak completions](https://github.com/eliottcassidy2000/math/commit/efcac76559e1446917a7d3e17711a4e2b27941c3) separate under one-site exchanges into components of 5 and 26. Their known exchange barrier allows a retreat from 200 to 198 sites. The [global depth-29 cutoff at size 198](https://github.com/eliottcassidy2000/math/blob/34b8ad1f9bd87985934e7dc0d1d1b1c20d8205c1/05-knowledge/results/hardy_gilbreath_gap20_completion_sharp_binary_depth_20261212.md) is not a cost one must pay along an exchange path.

**Result.** Each of the four direct cross-component peak pairs has a bridge whose six visited sets are *all* binary first at depth 13. All six sets contain every original base shape. For each pair, exactly four of its 36 direct retreat-and-return paths have this property. This simultaneously attains the least site retreat and least possible depth along any peak-to-peak route: a floor of 199 cannot connect the components by the known exchange barrier, and no peak is binary below 13.

Moreover the depth-13 peaks of the small component (5) and of the large component (20) are each already connected by single-site exchanges at 200 sites. Hence all 25 depth-13 peaks are connected, through these bridges, without ever going below 198 sites or above entry depth 13. The same statement at depth budgets 15 and 16 connects 30 and 31 peaks, respectively. These depth budgets are sharp for their peak sets because endpoints count.

## A concrete bridge and completeness of the direct calculation

Use half-offsets. Start with omitted set {39,74,222,288,414,527,588,617}. Omit 140, then omit 567. At size 198 swap the omitted 39 for 18. Then restore 588 and 222. The sizes are 200,199,198,198,199,200. Direct residue tests and literal difference rows verify every step.

For a direct pair let A,D be their omission sets. The union has size 11 and each exclusive part has size three. The direct paths being counted remove two sites from the first peak, exchange a site at size 198, then add two sites toward the other peak. To be able to do this in five moves, the two ten-omission sets must be the union minus one exclusive element of D and minus one exclusive element of A, respectively. Each of the two removals and each of the two restorations can be done in either order. Thus there are 3×3×2×2=36 paths; the replay checks every one. Within each peak component the smaller depth-induced swap graphs are counted directly.

This is a route between marked residue shapes. It does not show actual prime occurrences, a general gap-20 binary cutoff, or that all size-198 shapes are easy.

## Replay

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const force=[[3,1],[5,1],[7,6],[11,9],[13,4],[17,9],[19,2],[23,6],[29,26],[31,26],[37,3],[41,37],[43,22],[53,49]];
function occ(S){
 return Q.filter(p=>p>2&&p<=S.length).every(p=>new Set(S.map(x=>x%p)).size<p);
}
const E=Array.from({length:738},(_,x)=>x).filter(x=>force.every(([p,r])=>x%p!==r));
const hc=[78,444,576,828,1054,1176,1234].map(x=>x/2),jc=[36,280,576,828,1134,1234].map(x=>x/2),u=[148,504,804,1078].map(x=>x/2);
function get(M){
 const W=E.filter(x=>!M.includes(x)), a=W.slice(1).map((x,i)=>x-W[i]);let d=0,n=a.length;
 if(!B.every(s=>s.every(x=>W.includes(x)))||!occ(W))throw Error("inadmissible or loses menu");
 for(;a.slice(0,n).some(x=>x>1);d++,n--)for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
 return d;
}
let out=[];
for(const x of u){
 const A=sort([...hc,x]), D=sort([...jc,x,527]), ab=A.filter(y=>!D.includes(y)),ba=D.filter(y=>!A.includes(y)),C=sort([...new Set([...A,...D])]);
 const g=[get(A),get(D)], win=[];let best=999,npaths=0;
 for(const b of ba)for(const a of ab){
  const X=C.filter(y=>y!==b), Y=C.filter(y=>y!==a);
  for(const z of ba.filter(y=>y!==b))for(const w of ab.filter(y=>y!==a)){
    const path=[A,sort([...A,z]),X,Y,sort([...D,w]),D], depth=path.map(get);
    const cost=Math.max(...depth);npaths++;
    if(cost<best){win.length=0;best=cost;}
    if(cost===best)win.push({path,depth});
  }
 }
 out.push({x,g,best,npaths,optimal:win.length,first:win[0]});
}
if(out.some(x=>x.best!==13||x.npaths!==36||x.optimal!==4))throw Error("direct bridges");
const AP=[...u,422].map(x=>sort([...hc,x])), DP=[...u.flatMap(x=>[8,297,353,527,557,729].map(y=>[x,y])),[270,353],[480,729]].map(e=>sort([...jc,...e]));
function cs(P,d){
 const V=P.filter(x=>get(x)<=d),seen=new Set(),sizes=[];
 for(let i=0;i<V.length;i++)if(!seen.has(i)){
  const t=[i];seen.add(i);for(let k=0;k<t.length;k++)for(let j=0;j<V.length;j++)if(!seen.has(j)&&V[t[k]].filter(x=>!V[j].includes(x)).length===1){t.push(j);seen.add(j);}sizes.push(t.length);
 }
 return sizes;
}
const sizes=[13,15,16].map(d=>[d,cs(AP,d),cs(DP,d)]);
if(JSON.stringify(sizes)!=="[[13,[5],[20]],[15,[5],[25]],[16,[5],[26]]]")throw Error("peak component sizes");
console.log({sizes,out});

```
