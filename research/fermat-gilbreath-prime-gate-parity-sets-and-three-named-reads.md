# Parity sets close the depth-16 prime gate replay; three reads close depth 10

**Finite only.** This extends [Euclid's published two-million-prime replay](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/euclid-gilbreath-actual-prime-two-million-gate-filter.md) and the [alternating terminal veto](https://github.com/eliottcassidy2000/math/blob/f63faca2ea788f4c0e22562369bfeeee02c86d34/research/heraclitus-gilbreath-alternating-terminal-ladder-veto.md). Same six starting folds 10,30,60,100,122,150; same even-lane binary and cap≤3 eligibility; same consecutive odd primes. A certified cap and the binary-lane promise remain required input. This does not establish them from parity and does not test the prime-2 leading wall.

## Keep a parity set at each height site

If an odd-lane height has known parity p, don't read its magnitude: initialize its domain to all x in [0,M] with x≡p (mod 2). At most two values occur. For binary gate c update successive domains S,T by the exact local set

    { ||x−c|−|y−c|| : x∈S, y∈T }.

This contains all realizable values by induction, even though overlap correlations are forgotten (both children may refer back to a shared parent). Each domain stays in one parity by reduction of absolute differences mod 2. The even lane evolves by XOR. At the end, subtract its surviving bit in absolute value from each possible odd height; declare cold iff every result is ≤1. The input parity of a folded row can be obtained from the actual consecutive primes' mod-four colors by iterated XOR; no individual odd magnitude is read by this domain filter. It never assumes a single spike or binary background of *odd* heights.

| Double depth | Eligible | Old charge passes | Cold by parity sets alone | Still open after charge, ladder and sets | Actual hot after final step |
|---:|---:|---:|---:|---:|---:|
| 6 | 15,881 | 1,436 | 15,769 | 100 | 8 |
| 10 | 12,166 | 190 | 12,158 | 7 | 0 |
| 16 | 9,424 | 7 | 9,424 | 0 | 0 |

Among the seven old depth-16 passes, the first whole odd-domain row becomes binary after 3,5,5,5,5,6,9 double steps, in increasing order of last prime 607213, 1847689, 1847737, 1847777, 1847789, 1847809, 1978063. In particular this discharges the six not removed by the alternating ladder without any extra odd-height reads.

**Endpoint correction.** The earlier pseudocode used the odd height before the final ordinary step to tally 13 hot at depth 6. The two remaining scalar heights are [1,2] in five such cases, hence the actual last difference is 1. Independent trial division and a direct full triangle from the raw consecutive prime list give [1,2] for last primes 407377, 1241173, 1724689, 1767187, 1890289. The charge test remains necessary, and all eight genuine hot apices survive the combined filter.

## Exactly three shared named height reads for the seven depth-10 residuals

For each residual enumerate every cap≤3 completion of the odd heights consistent with their parities; the even heights are already known from their parity and binary promise. Apply direct absolute differences all the way to the apex. A proposed extra read rules out a hot completion only if that completion disagrees at the read site with the actual folded height. Seven residuals and their hot-completion counts are:
    
| Last prime | Fold | Hot alternatives without added reads | Shared read (fold, terminal prime of that cell) |
|---:|---:|---:|---|
| 8933 | 10 | 62 | (10,8837) |
| 8951 | 10 | 1 | (10,8837) |
| 1446829 | 30 | 2 | (30,1446619) |
| 1446889 | 30 | 1 | (30,1446619) |
| 1446901 | 30 | 1 | (30,1446619) |
| 1552079 | 30 | 32 | (30,1551853) |
| 1552121 | 30 | 32 | (30,1551853) |

All three named folded heights are 1. A folded height is addressed by its depth and the last prime in its own cone, **not** by its relative offset within the candidate panel. In each of the three geographically disjoint clusters there is a residual with a hot completion at the supplied parity and cap, so a named height outside that cluster cannot supply any information in the stated per-panel completion model. One read per cluster is therefore necessary, and this bank attains it. This optimality does not rule out prime relations imposing new cross-window constraints or other types of queries.

## Replay

The two functions below return eligible windows and propagate the conservative domains; the 'keep' switch leaves all eligible rows in the output. For the named-height step enumerate parity completions, apply exact differences, and intersect the disagreement sets with a bank. The cell at odd-lane index i is named by the (fold+2i+2)-th zero-based prime of the raw interval. The first depth-10 residual has only one successful one-cell read (i=5); overlap among nearby windows is why just three global reads suffice.

```js
const scan=(limit=2000000, depth=[10,30,60,100,122,150],T=16, keep=false)=>{
const c=new Uint8Array(limit+1);for(let i=2;i*i<=limit;i++)if(!c[i])for(let j=i*i;j<=limit;j+=i)c[j]=1;
const primes=[3],D=new Uint32Array(Math.max(...depth)+1), B=2*(T+1),buf=depth.map(()=>new Uint32Array(B)),rows=[];let p0=3,k=-1, eligible=0;
for(let p=5;p<=limit;p+=2)if(!c[p]){
let q=(p-p0)/2;p0=p;primes.push(p);k++;
for(let j=0;j<=Math.min(k,D.length-1);j++){let t=D[j];D[j]=q;q=Math.abs(q-t)}
for(let z=0;z<depth.length;z++){const j=depth[z],b=buf[z];b[k%B]=D[j];const i=k-B+1;if(i<j)continue;
let row=Array.from({length:B},(_,u)=>b[(i+u)%B]);let M=Math.max(...row);if(M<2||M>3||row.some((x,u)=>!(u&1)&&x>1))continue;eligible++;
if(keep){rows.push({p,start:primes[i-j], j,M,row});continue}let g=row.filter((_,u)=>u&&!(u&1));let gates=[],cost=Array(T+1).fill(0),alt=0;
while(g.length){gates.push(g);if(g.length>=3&&(g.length&1)&&g.every((v,i)=>v===(1^(i&1))))alt=g.length;cost=g.map((v,i)=>Math.min(cost[i],cost[i+1])+v);g=g.slice(1).map((v,i)=>v^g[i]);}
if(cost[0]<=M-2)rows.push({p,start:primes[i-j],j, M,row,gates,alt,cost:cost[0]});
}}
return {eligible,rows}}
;
const envelope=({row,M})=>{const scalar=[];const F=(x,y,b)=>Math.abs(Math.abs(x-b)-Math.abs(y-b));let b=row.filter((_,i)=>!(i&1)),h=row.filter((_,i)=>i&1),a=h.map(x=>(x%2?2:1)|(x%2+2<=M?1<<(x%2+2):0)), cost=a.map(()=>0),term=0,first=0,steps=0;
while(h.length>1){let nn=h.length-1, aa=[],hh=[],bb=[],cc=[];
if(nn>=3&&(nn&1)&&b.slice(1).every((g,i)=>g===(1^(i&1))))term=nn;
for(let i=0;i<nn;i++){let m=0;for(let x=0;x<=M;x++)if((a[i]>>x)&1)for(let y=0;y<=M;y++)if((a[i+1]>>y)&1)m|=1<<F(x,y,b[i+1]);aa.push(m);hh.push(F(h[i],h[i+1],b[i+1]));cc.push(Math.min(cost[i],cost[i+1])+b[i+1]);bb.push(b[i]^b[i+1]);}
a=aa;h=hh;cost=cc;b=bb;steps++;
if(!first&&a.every(x=>x<4))first=steps;}
return {can:cost[0]<=M-2, hot:Math.abs(h[0]-b[0])>1,env:a[0],term,first,apex:Math.abs(h[0]-b[0]), before:h[0], tail:b[0], cold:(a[0]>>(2+b[0]))===0};};
for (const T of [6,10,16]) {
  const {eligible,rows}=scan(2000000,[10,30,60,100,122,150],T,true);
  const rs=rows.map(envelope);
  console.log(T,eligible,rs.filter(r=>r.can).length,
    rs.filter(r=>r.cold).length,rs.filter(r=>r.can&&!r.term&&!r.cold).length,
    rs.filter(r=>r.hot).length);
  if(rs.some(r=>r.hot&&(!r.can||r.term||r.cold))) throw Error("unsound rejection");
}
```
