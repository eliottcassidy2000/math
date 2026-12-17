# Exact singular-series ranking for joint Gilbreath alias hulls

[The two minimum wheel-admissible placements](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md), of lengths 722 and 1220, were ruled out as actual consecutive-prime windows through 10^16 by [the named finite sieve](https://github.com/eliottcassidy2000/math/blob/4cdd45108d51607ab2212fd0f5fc26c4bb9f248f/research/gilbreath-minimum-joint-modular-hulls-actual-prime-exclusions.md). The [next ranking through prime 31](https://github.com/eliottcassidy2000/math/blob/240b00f78229b742c8fc148e01b28c8c3a3dfd28/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md) uses only part of the singular series. The remaining ranking factors are finite and computable; they **reverse the width-13 recommendation**.

## Exact ranking, not a prime existence claim

For a fixed set of required offsets S of size k, let ν_p be the number of occupied residues modulo p. The prime-tuple singular series has local factor (1−ν_p/p)/(1−1/p)^k. For two sets of the same cardinality and with span bounded by H, every factor above H agrees, since distinct offsets cannot collide there. Thus comparative scores are **exact** integer comparisons of ∏_{p≤H}(p−ν_p). This says nothing unconditional about actual counts. A [guard-placement analogue](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) is to compare the complete relevant obstruction, not a prefix of it.

The complete census uses the classified mod-5 four-gram and mod-15 five-gram collision families, includes compatible overlaps, and compares only full-size unions of 28 and 32 required sites, respectively. There are 42 distinct eligible offset sets through width-13 hull 900 and 108 through width-15 hull 1500. Ratios below are relative to the minimum hull in each family and truncated for display.

| Family | Hull | Tail half-gap | Shift / order | Starts mod 31# | Full series ratio |
|---|---:|---:|---|---:|---:|
| Width 13 | 722 | 1 | 480 / A first | 1600 | 1 |
| Width 13 | 756 | 3 | 510 / B first | 8800 | 5.14958 |
| Width 13 | 776 | 13 | 510 / B first | 10400 | 5.99760 |
| Width 13 | 782 | 16 | 510 / B first | 10800 | 5.65081 |
| Width 13 | **860** | 55 | 510 / B first | 10400 | **6.46336** |
| Width 15 | 1220 | 7 | 930 / A first | 504 | 1 |
| Width 15 | 1242 | 3 | 690 / B first | 2079 | 5.79282 |
| Width 15 | **1292** | 28 | 690 / B first | 2520 | **8.14692** |

Width-13 loop variable is 61 for these rows. Width-15 loop variable is 47 for hull 1220 and 182 for hulls 1242 and 1292. For width 13 the 782 candidate was first on the 31-wheel and ranks fourth on the full series. Among candidates with no larger span than 782, hull 776 has the highest full series. The width-15 winner remains 1292 under both scores. The complete full-series span frontiers are 722,732,746,756,776,860 and 1220,1242,1254,1292 up to the stated caps.

## A second exact score for unwanted primes

For every even unwanted offset z **inside either prescribed window** (not in the intervening free region), compute S(S∪{z})/S(S), writing S(.) here for the singular series. The sum of these ratios is the first-moment coefficient for extra primes *conditional on the wanted sites all being prime*, if the usual Hardy–Littlewood predictions for these fixed prime tuples hold; the expected count is asymptotic to this coefficient divided by log X. Comparing the coefficient across hulls of the same family again needs only finite arithmetic: the tail and the ∏_{p≤H}(1−1/p)^−1 multiplier cancel in the ratio. A zero summand certifies that this particular extra is forced composite for all sufficiently large starts having the wanted sites prime. A nonzero summand does not certify a prime, and the first moment does not give the full distribution of extras.

| Hull | Relative extra-prime coefficient | Forced holes / even holes | Highest-score extra offset |
|---:|---:|---:|---:|
| 722 | 1 | 152 / 216 | 582 |
| 756 | 1.01608 | 150 / 220 | 626 |
| 776 | 1.15158 | 162 / 240 | 710 |
| 782 | 1.19851 | 165 / 246 | 42 |
| 860 | 1.63314 | 214 / 324 | 812 |
| 1220 | 1 | 192 / 260 | 1142 |
| 1242 | 2.53539 | 348 / 522 | 926 |
| 1292 | 2.77574 | 381 / 572 | 380 |

For the next finite sweep I would pick **756** for near-minimum predicted extra burden, or **776** instead of 782: 776 is shorter, has about 6% higher full wanted-prime score, and has a lower predicted extra burden. The 860 and 1292 champions optimize the wanted tuple score alone. The numbers here neither prove any of the required sites prime nor replace the actual guard calculation.

```js
const assert=(x)=>{if(!x)throw Error("certificate")};
const eq=(a,b)=>assert(JSON.stringify(a)===JSON.stringify(b));
const P=[2,3,5,7,11,13,17,19,23,29,31];
const off=a=>a.reduce((v,x)=>[...v,v.at(-1)+2*x],[0]);
const wheel=(a,p)=>new Set(a.map(x=>x%p)).size<p;
function depth(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;
 w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return null;}
const record=(w,k)=>JSON.stringify([w.slice(0,k),w.slice(-k),
 Array.from({length:w.length-k+1},(_,i)=>w.slice(i,i+k).join(",")).sort()]);
const four=(y,z)=>[[1,2,4,8,16,2,4,8,y,2,4,8,z],[1,2,4,8,y,2,4,8,16,2,4,8,z]];
const five=(y,z)=>[[1,2,4,8,16,y,4,8,16,2,4,8,16,2,z],[1,2,4,8,16,2,4,8,16,y,4,8,16,2,z]];
function census(k,H){
 const f=k===4?four:five, C=k===4?118:182, out=[];
 for(let y=k===4?31:17;C+2*(y+1)+2<=H;y+=15)
 for(let z=1;C+2*(y+z)+2<=H;z++){
  const [a,b]=f(y,z);if(depth(a)===depth(b))continue;
  const [A,B]=[off(a),off(b)], L=A.at(-1);
  assert(L===C+2*(y+z)&&L===B.at(-1));
  if(!P.every(p=>wheel(A,p)&&wheel(B,p)))continue;
  for(const rev of [false,true]) {
   const [X,Y]=rev?[B,A]:[A,B];
   for(let h=2;h+L<=H;h+=2){
    const Z=Y.map(x=>x+h);
    if(h<=L&&(X.some(x=>x>=h&&!Z.includes(x))||Z.some(x=>x<=L&&!X.includes(x))))continue;
    if(P.every(p=>wheel([...X,...Z],p)))out.push([y,z,rev,h,L,depth(a),depth(b)]);
   }
  }
 }return out;
}

const psearch=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
function rank(k,H){const ps=Array.from({length:H+1},(_,p)=>p).filter(psearch), f=k===4?four:five, rows=census(k,H), K=2*(k===4?14:16);
const seen=new Map();
for(const row of rows){const [y,z,rev,h,L]=row, w=f(y,z), o=rev?[w[1],w[0]]:w, sites=[...new Set(off(o[0]).concat(off(o[1]).map(x=>x+h)))].sort((a,b)=>a-b);
 if(sites.length!==K)continue;
 const key=sites.join(",");
 if(seen.has(key)){seen.get(key).representations++;continue;}
 let s=1n,s31=1n; const deltas={};
 for(const p of ps){const size=new Set(sites.map(x=>x%p)).size,v=BigInt(p-size);s*=v;if(p<=31)s31*=v;else if(size<K)deltas[p]=K-size;}
 seen.set(key,{row,ss:s,ww:s31,representations:1,deltas,H:L+h});
}
const cmp=(a,b)=>a>b?-1:a<b?1:0, all=[...seen.values()], sort=which=>[...all].sort((a,b)=>cmp(a[which],b[which])||a.H-b.H);
const a=sort("ss"), b=sort("ww"), maxH=a.filter(x=>x.ss===a[0].ss);
const inMin=all.filter(x=>x.H===Math.min(...all.map(x=>x.H)));
let cur=[];for(const H of [...new Set(all.map(w=>w.H))].sort((a,b)=>a-b)){
 const x=a.find(x=>x.H<=H);
 if(!cur.length||x.ss>cur.at(-1).ss)cur.push(x);
}
const ratio=(n,d)=>Number(n*1000000000n/d)/1e9;
const clip=x=>[x.row,x.ww.toString(),x.H,x.deltas,ratio(x.ss,inMin[0].ss),x.ss===maxH[0].ss];
return {n:all.length,all:nrec(rows),champ:a.slice(0,3).map(clip),wheel:b.slice(0,3).map(clip),minimum:inMin.map(clip),frontier:cur.map(clip),ties:maxH.length,optWheelRk:1+a.filter(x=>x.ss>b[0].ss).length, optTrueWheelRk:1+b.filter(x=>x.ww>a[0].ww).length};
}
function nrec(r){return r.length;}

function holes(k,H){
 const ps=Array.from({length:H+1},(_,p)=>p).filter(psearch), rows=census(k,H),f=k===4?four:five,K=2*(k===4?14:16);
 const all=[];
 for(const row of rows){
  const [y,z,rev,h,L]=row, w=f(y,z),o=rev?[w[1],w[0]]:w,sites=new Set(off(o[0]).concat(off(o[1]).map(x=>x+h)));
  if(sites.size!==K)continue;
  const es=[...new Set(Array.from({length:L/2+1},(_,i)=>[2*i,h+2*i]).flat())].filter(x=>!sites.has(x));
  const local=ps.map(p=>{const s=new Set([...sites].map(x=>x%p));return [p,s,p-s.size];});
  let s=1n;for(const [p,o,g] of local)s*=BigInt(g);
  let forced=0,acc=0n,peak=0n,top=[];
  for(const x of es){
   let v=1n;for(const [p,o,g] of local){const n=g-Number(!o.has(x%p));if(!n){v=0n;break;}v*=BigInt(n);}
   if(!v)forced++;
   if(v>peak){peak=v;top=[];}if(v===peak)top.push(x);acc+=v;
  }
  all.push({row,span:h+L,s,es:es.length,forced,acc,peak,top});
 }
 const q=all.sort((a,b)=>a.s>b.s?-1:a.s<b.s?1:0);
 const v=all.find(x=>x.span===(k===4?722:1220)),t=all.find(x=>x.span===(k===4?782:1292));
 const ratio=(x,y)=>Number(x*1000000000n/y)/1e9;
 const p2=ps.reduce((x,p)=>x*p/(p-1),1);
 const d=all.find(x=>x.span===(k===4?756:1242)), e=all.find(x=>x.span===(k===4?776:1292));return [v,d,e,t,q[0]].map(x=>({row:x.row,span:x.span,es:x.es,forced:x.forced,baselineRel:ratio(x.s,v.s),conditionalExpectedExtrasTimesLogBeforeUniversalTail:ratio(x.acc,x.s)*p2,relativeToMinimal:ratio(x.acc*v.s,x.s*v.acc),peakRelative:ratio(x.peak*v.s,x.s*v.peak),largestRiskOffsets:x.top}));
}


const R=[rank(4,900),rank(5,1500)], E=[holes(4,900),holes(5,1500)];
eq(R.map(x=>[x.n,x.ties,x.champ[0][2],x.wheel[0][2],x.optWheelRk]),[[42,1,860,782,4],[108,1,1292,1292,1]]);
eq(R.map(x=>x.frontier.map(v=>v[2])),[[722,732,746,756,776,860],[1220,1242,1254,1292]]);
for(const x of R)console.log(x.frontier.map(v=>[v[2],v[0],v[1],v[4]]));
for(const x of E)console.log(x.map(v=>[v.span,v.relativeToMinimal,v.forced,v.es]));

```
