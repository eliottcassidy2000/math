# Erdős #151: 110 no-touch free edges at maximum degree nine

**Finite-exact extension of the degree-nine lemma.** At order at least 40, if maximum degree is nine and at most 110 edges lie in no triangle, none touching a degree-nine vertex, there is a ten-vertex set containing no ambient maximal clique of size at least two. This is not the marked case or unrestricted #151.

The [109-edge support atlas](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md) gives the structural reductions and the blocker list. At 110 the same 43 ledger rows survive. The only chart family in which its four square-weight profiles fail has eight simple parents, 21 supports, 15 core supports, and at most 44 uncharged blockers. Instead of insisting on equal prices for the simple mates of each square, weight the actual pair (square, chosen mate).

For each variant v assign a nonnegative integer weight w(v). Its four possible blockers are the two opposite-representative pairs and the two support-to-mate pairs not incident to the chosen parent. Let B(e) be the sum of weights of variants that the prospective edge e can block. The certificate is

    sum_v w(v) > sum of the U largest values B(e).

A set of at most U blockers cannot cover all variants, by the union bound with weights. This is a witness for the whole chart, independent of the actual blockers in the input graph. Multiplicative reweighting is only a way to find integer weights: start with uniform weight, promote variants missed by the top-U list, and demote those hit repeatedly. The replay accepts only after the strict integer inequality. It uses all 96 residual labeled chart instances. At most three updates suffice; minimum accepted margin is 544 in the replay's weight units. The earlier profiles handle the remaining charts. There is no claimed sharpness at 110.

The [compatible gcd charges](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/fractional-one-sided-compatible-gcd-charging.md) suggest weighting actual incidences, while [true-twin spoke states](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/true-twin-spoke-states.md) suggest retaining the label dropped by a symmetric quotient. Here that label is the mate rather than the support shape.

Archive draws: [cocomplement involution versus the doubling tower](https://github.com/eliottcassidy2000/math/blob/b8c709a94f9e25f0b60bfa738e6c9d89b50af43b/07-reflections/two-erdos-problems-one-prime-s653.md) for separating the symmetry from the dynamical update; [three-site harmonic observers](https://github.com/eliottcassidy2000/math/blob/88c013ad1e07c07789cfb258e5c6395144bdf5b3/07-reflections/rank-plus-one-harmonic-observers-across-lrc-jc-and-finite-groups-kps-S193.md) for paying attention to which relations a small bank measures; [Chan–Pak tagged star inverses](https://github.com/eliottcassidy2000/math/blob/d4ed3e31d9bb3bbc420c7e0b50213cc65dcaf5c1/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/STAR_INVERSE_4096.md) for moving auxiliary choices with the local structure rather than padding unmarked data. These are method analogies, not implications.

## JavaScript replay

```js

function cert(x,N=1500){
let cycles=x.val[3], edges=x.val[4];
 let cols=new Map, opts=[];
 const id=k=>{if(!cols.has(k))cols.set(k,cols.size);return cols.get(k)};
 for(let {es,rs} of cycles)for(let r of rs){
   let o=[id(100*Math.min(es[0],es[2])+Math.max(es[0],es[2])),id(100*Math.min(es[1],es[3])+Math.max(es[1],es[3]))];
   for(let i of es)if(!edges[i].includes(r))o.push(id(3000+i*9+r));
   opts.push(o);
 }
 let n=opts.length,k=cols.size,W=Array(n).fill(1024),z=new Array(k),I=Array.from({length:k},(_,i)=>i),selected=new Uint8Array(k);
 for(let t=0;t<N;t++){
   z.fill(0);let total=0;
   for(let i=0;i<n;i++){let w=W[i];total+=w;for(let j of opts[i])z[j]+=w;}
   I.sort((a,b)=>z[b]-z[a]||a-b);
   let bill=0;selected.fill(0);
   for(let i=0;i<x.U;i++){bill+=z[I[i]];selected[I[i]]=1}
   if(bill<total)return [t,total-bill,W];
   for(let i=0;i<n;i++){
      let m=0;for(let j of opts[i])m+=selected[j];
      W[i]= Math.max(1, Math.floor((W[i]*[1180,1000,847,718,609][m]+500)/1000));
   }
   if(Math.max(...W)>1e10)W=W.map(w=>Math.max(1,Math.round(w/1000)));
 }
 return null;
}
let refined=0,iterations=0,slack=Infinity;
const rows=[];
for(let u=30;u<=31;u++)for(let e=5;e<=36;e++)
 for(let w=0;w<=9;w++)for(let D=w;D<=11;D++)
  for(let t=0;t<=2+w-D;t++){
   const C=Math.min(e-Math.ceil(w/2),(9-w)*(8-w)/2);
   for(let b=Math.max(w+t,3*u-72+2*e+D-w+t-C);b<=u;b++)
    for(let A=w;A<=Math.min(D,9,b-t);A++){
      const F=b-A-t;
      const lo=2*b-A-t,hi=Math.min(2*b-A+6*t,6*Math.min(D,9),
        72-2*e-D-2*(u-b),D<9?56-D-(u-b):Infinity);
      let loss=(9-w)*(8-w)/2;
      // w=7, b=29, one clean outsider uses both nonsimple parents.
      if(u===30&&e===5&&D===9&&w===7&&b===29&&t===0)loss=0;
      const j=Math.max(0,F-6*(9-A)-loss,b-w-t-6*Math.min(9-w,D-w));
      for(let h=lo;h<=hi;h++)if(h+j<=110)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }
function board(mk,E,limit){
 const edges=[],M=Array.from({length:9},()=>Array(9).fill(-1));
 for(const [a,b] of E){M[a][b]=M[b][a]=edges.length; edges.push([a,b]);}
 let cycles=[];
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=a+1;c<9;c++)for(let d=a+1;d<9;d++)if(b<d&&b!==c&&c!==d&&M[a][b]>=0&&M[b][c]>=0&&M[c][d]>=0&&M[d][a]>=0){
   let vs=[a,b,c,d], es=[M[a][b],M[b][c],M[c][d],M[d][a]],rs=vs.filter(v=>mk>>v&1);
   cycles.push({n:4-rs.length,es,rs});
 }
 const opts=[[12,12,12],[24,24,12],[12,12,9],[24,24,6]];
 let best=-Infinity, bestOpt;
 for(const weights of opts){
   let bill=new Map, tot=0;
   const add=(k,v)=>bill.set(k,(bill.get(k)||0)+v);
   for(const {n,es,rs} of cycles){
     let w=weights[n]; if(!w)continue;
     tot+=w;
     add(100*Math.min(es[0],es[2])+Math.max(es[0],es[2]),w);
     add(100*Math.min(es[1],es[3])+Math.max(es[1],es[3]),w);
     for(let i=0;i<4;i++)for(let r of rs)if(!edges[es[i]].includes(r))add(3000+es[i]*9+r,w/rs.length);
   }
   let margin=tot-[...bill.values()].sort((x,y)=>y-x).slice(0,limit).reduce((s,v)=>s+v,0);
   if(margin>best){best=margin;bestOpt=weights;}
 }
 if(best<=0){ const r=cert({val:[0,0,0,cycles,edges],U:limit},10);
 if(!r)throw Error('uncertified shape');
 refined++; iterations=Math.max(iterations,r[0]); slack=Math.min(slack,r[1]);return [1,bestOpt,cycles.length];}
 return [best,bestOpt,cycles.length];
}
function scans(cap){
 const sets=(n)=>Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1));
 let mins={};
 function accept(key,p,U,typ){
   let val=board(typ===7?127:255,p,U);
   if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 for(let d=0;d<=1;d++)for(let l=5-d;l<=6-d;l++)for(let k=l;k<=6-d;k++){
 let z=l+k+d;if(z+d<11||z+d>12)continue;
 let m=23-z;if(m>12)continue;
 for(let a=1;a<=3;a++) {
 let b=7-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(7))if(L.length===l)for(const R of sets(7))if(R.length===k){
 let p=[...base,...L.map(i=>[i,7]),...R.map(i=>[i,8])];if(d)p.push([7,8]);
 if(Array.from({length:7},(_,i)=>p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
 accept([7,d,l,k,m].join("/"),p,cap-53-m,7);
 }
 }
 }
 }

 for(const [w,E,h,maxD] of [[8,21,51,6],[8,22,52,6],[7,21,50,5],[7,22,52,6]])
 for(let m=E-maxD;m<=16;m++)for(let a=1;a<=4;a++) {
 let b=8-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(8))if(L.length===E-m){
 let p=[...base,...L.map(i=>[i,8])];
 for(let ns=w===7?0:8;ns<=(w===7?7:8);ns++){
  const mk=w===7?255^(1<<ns):255;
  if(Array.from({length:8},(_,i)=>i===ns?0:p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
  let key=[w,E,h,m].join("/");
  let val=board(mk,p,cap-h-m-(w===7&&E===21?5:0));
  if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 }
 }
 }
 return mins;
}


// Confirm that every surviving ledger row falls in one of the covered regimes.
if(rows.length!==43)throw Error("row count");
for(const {u,e,D,w,b,t,h,A,j} of rows){
 const F=b-A-t;
 if(w===9&&A===9){
   if(F>20)continue;
   if(F<19||110-h-F>=(F===19?48:60))throw Error("nine-mate price");
 }else if(w===8&&A===9){
   if(F>20)continue;
   if(F!==20||4*(110-h-F)>=3*60)throw Error("eight-mate price");
 }else if(w===7&&A===9){
   if(u!==30||e!==5||D!==9||t!==0||j!==20||b<29||b>30)throw Error("seven / nine");
   if(3*(110-h-20-(b===29?3:0))>=2*60)throw Error("seven / nine price");
 }else if(w===7&&A===7){
   if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?51:53))throw Error("seven / seven");
 }else if(A===8){
   if(w===7){
     if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?50:52))throw Error("seven / eight");
   }else if(w===8){
     if(u!==30||e!==5||F<21||F>22||b<29||b>30||
       (b===29?(h!==50||D!==9||t!==0):(h<(F===21?51:52))))throw Error("eight / eight");
   }else throw Error("eight usable");
 }else throw Error("unexpected");
}
const ans=scans(110);
if(Object.keys(ans).length!==8||Object.values(ans).some(([m])=>m<=0))throw Error(JSON.stringify(ans));


if(refined!==96||iterations!==3)throw Error(JSON.stringify({refined,iterations,slack}));

if(slack!==544)throw Error("margin");
console.log({rows:rows.length,refined,iterations,slack});
```
