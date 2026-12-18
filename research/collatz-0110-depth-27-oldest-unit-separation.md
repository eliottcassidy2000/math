# Exact 0110 inverse seams through depth 27

This extends [Shannon's depth-eight seam](https://github.com/eliottcassidy2000/abstract-structures/blob/dde0d4171d5dffbde762689478df3c08d46cbbfa/abstract-concepts/collatz-0110-inverse-seam-order-wrap-and-depth-eight.md). Both named odd starts stay in the first band for the backward history and have the fixed forward 122 valuation word on band record 0→1→1→0. The minima below range over all integer band bases, not a scan of small bases. “Unit” means that both oldest sites are nonzero mod 3.

| Depth | Minimum gap | Earliest base | Minimum with unit | Earliest base with unit |
|---:|---:|---:|---:|---:|
| 9 | 782784 | 3896502 | 782784 | 3896502 |
| 10 | 1259712 | 11655249 | 1259712 | 15774033 |
| 11 | 5038848 | 47487057 | 5038848 | 59814225 |
| 12 | 22197888 | 104673462 | 22197888 | 104673462 |
| 13 | 22197888 | 104673462 | 22197888 | 160477521 |
| 14 | 61725888 | 670085457 | 61725888 | 839954769 |
| 15 | 367835904 | 3409705041 | 367835904 | 4407210321 |
| 16 | 470655360 | 3471883638 | 470655360 | 3471883638 |
| 17 | 470655360 | 7903359313 | 470655360 | 7903359313 |
| 18 | 470655360 | 16493293905 | 470655360 | 16493293905 |
| 19 | 10021791744 | 94607814993 | 10021791744 | 94607814993 |
| 20 | 10021791744 | 94607814993 | 25265566656 | 325730939217 |
| 21 | 180831180672 | 845121372630 | 180831180672 | 1209120371025 |
| 22 | 471573969984 | 5544116203857 | 471573969984 | 5544116203857 |
| 23 | 865537560576 | 4861897002582 | 865537560576 | 4861897002582 |
| 24 | 3803643220032 | 26417657262417 | 3803643220032 | 26417657262417 |
| 25 | 3803643220032 | 26417657262417 | 7364088654912 | 103805585961297 |
| 26 | 7364088654912 | 133492399911249 | 7364088654912 | 133492399911249 |
| 27 | 41491437734592 | 567753003020625 | 41491437734592 | 838579554136401 |

Two different effects show up. The ordinary gap is flat for depths 16,17,18 (470,655,360). At depth 20, adding the oldest-site unit condition does not simply delay the first base: it first changes the optimum, **10,021,791,744 → 25,265,566,656**. At depth 25 the gap again changes under that condition, **3,803,643,220,032 → 7,364,088,654,912**; the next ordinary depth then reaches the same value. The equal ordinary depth-19/20 minima use the same initial pair and band base. Thus the mark on where the inverse word stops is indispensable.

## Why the longer search stays small

Apply the necessary real-band condition z_i≤2z_j for all marked sites to each partial word *before* generating its children. Each inequality is affine in the starting x. A rejected prefix cannot return to the band retroactively, so discarding it is sound. Of the 2^27 nominal words at depth 27 only 46 survive this early one-sided pruning; the exact paired interval check still decides whether those prefixes are attainable together. The scale interval and the residue are never minimized independently. The code additionally replaces repeatedly testing CRT representatives with one mod-3 digit lift at a time. Checking the least positive difference per word pair is complete because the returned witnesses lie within 64·3^d, the period of the pair differences.

This is a finite local result about eligible histories, not a claim of adjacency in a true cycle. To ask that requires the separate [inverse split rank-debit test](https://github.com/eliottcassidy2000/math/blob/723e8d0911ea9b75ffb5bebebd051ba8c41242f4/research/collatz-inverse-split-exact-rank-debit.md). The shared “keep the last named state” structure also appears in [the 3-to-27 Paley archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paley_3_27_moore_edge_grid_platonic_trade_lattice_20261209.md), where forgetting the field chart loses shift-level correlation although a valuation total survives.

## Exact replay

```javascript
function cd(a,b){if(b<0n)return cd(-a,-b);return a/b+(a%b>0n?1n:0n)}
const fd=(a,b)=>-cd(-a,b);
function solve(d,primitive){
 let A=[{w:"",p:1n,c:0n,s:1n,l:[[1n,0n,1n]]}];
 const L=64n*3n**BigInt(d);
function survive(w){
 let lo=4n,hi=null;
 for(const [p,c,s] of w.l)for(const [q,d,t] of w.l){
  const u=2n*q*s-p*t,v=2n*d*s-c*t;
  if(!u){if(v>0n)return false;}
  else if(u>0n){const n=cd(v,u);if(n>lo)lo=n;}
  else {const n=fd(v,u);if(hi===null||n<hi)hi=n;}
  if(hi!==null&&hi<lo)return false;
 }
 return hi===null||43n+64n*cd(lo-43n,64n)<=hi;
}
for(let i=0;i<d;i++){
 A=A.flatMap(w=>[1,2].map(a=>{
   const t=1n<<BigInt(a),p=t*w.p,c=t*w.c+w.s,s=3n*w.s;
   return {w:w.w+a,p,c,s,l:[...w.l,[p,c,s]]};
 })).filter(survive);
}
for(const w of A){let x=43n,m=1n;for(let i=0;i<d;i++,m*=3n){while((w.p*x-w.c)%(3n*m))x+=64n*m;}w.x=x;}
 let best=null;
 for(const a of A)for(const b of A){
  let D=(b.x-a.x+L)%L;if(!D)D=L;if(best&&D>best[0])continue;
  const x=a.x,sites=[...a.l.map(([p,c,s])=>[p*L/s,(p*x-c)/s]),...b.l.map(([p,c,s])=>[p*L/s,(p*(x+D)-c)/s])];
  let lo=0n,hi=null;
  const lows=[[0n,4n],...sites.map(([k,c])=>[k/2n,(c+1n)/2n])];
  const ups=[...sites.map(([k,c])=>[k,c,1n]),[9n*L,9n*x+5n,16n]];
  for(const [l,j] of lows)for(const [u,v,s] of ups){const aa=u-s*l,bb=s*j-v;if(!aa){if(bb>0n)hi=-1n;}else if(aa>0n){const t=cd(bb,aa);if(t>lo)lo=t;}else{const t=fd(bb,aa);if(hi===null||t<hi)hi=t;}}
  if(primitive){const [p1,c1]=sites[a.l.length-1], [p2,c2]=sites[sites.length-1];while((p1*lo+c1)%3n===0n||(p2*lo+c2)%3n===0n) lo++;}
  if(hi!==null&&lo>hi)continue;
  const m=lows.reduce((v,[j,k])=>v>j*lo+k?v:j*lo+k,0n);
  if(!best||D<best[0]||(D===best[0]&&m<best[1]))best=[D,m,x+L*lo,a.w,b.w];
 }
 return [A.length,...(best??[])];
}

for(let d=9;d<=27;d++){
 const a=solve(d,false),b=solve(d,true);
 if(a[1]>64n*3n**BigInt(d)||b[1]>64n*3n**BigInt(d))throw Error("search radius");
 console.log(d,a.map(String).join(" "),b.map(String).join(" "));
}
```
