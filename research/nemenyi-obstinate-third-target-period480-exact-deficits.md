# Exact third-target deficits at period 480: 70 and 97

Retain [Hardy's independently shifted 19-prime pair templates](https://github.com/eliottcassidy2000/math/blob/07b5a15e7e549af0e7a7f28461812225bbbb2fad/research/hardy-brier240-third-obstinate-target-defect.md) at N and N+2. Allow the two unused period-240 primes and every new period-480 prime to target N−2 or N+4, with all free phases chosen independently. The minimum numbers of uncovered phases are **70 at N−2** and **97 at N+4**, attained separately. This sharpens [the capacity lower bound](https://github.com/eliottcassidy2000/math/blob/ca2b6d9ca911753165c550805eaaf19066237715/research/euclid-obstinate-third-target-period480-capacity.md) only for this particular third-target problem; it does not exclude obstinate triples.

## The exact new inventory

The [published Cunningham/Mersenne factor table, row 480](https://devalco.de/mersenne_factor.html) gives seven new primes. The reproduction verifies the product of all listed factors and their orders by modular iteration, without factoring a new integer.

| Exact order | New primes | Total nominal capacity |
|---|---|---:|
| 32 | 65537 | 15 |
| 96 | 193, 22253377 | 10 |
| 160 | 414721, 44479210368001 | 6 |
| 480 | 23041, 14768784307009061644318236958041601 | 2 |

Thus the true total capacity is 33, not the generic 69 upper estimate. The geometry reduces the usable capacity further.

## CRT rows and resource allocation

The 480-slot board is the product of the 32-coordinate, the 3-coordinate, and the 5-coordinate. A new order-32 guard chooses an entire 15-cell row, order-96 guards choose one 5-cell line in a row, order-160 guards choose one 3-cell line, and order-480 guards choose points. **All of them are confined to a single named row.** Each old hole at period 240 produces the same cell in the two rows congruent modulo 16, so we keep sixteen 15-bit masks and process each twice.

On each row try up to two lines of each type; their union counts intersections once. Any unused slots for point guards can fill still-uncovered cells. The alternative row guard fills the row on its own. A 54-entry knapsack table combines rows with resource limits (1,2,2,2). This is exact since any local line or point corresponds to a valid CRT residue for its order and the seven prime choices are independent.

For the old spare primes of orders 40 and D (80 or 240), intersecting phase classes are nested. A nested pair can be replaced by a disjoint one without losing any hit, even in the presence of all new guards. The scan checks all 69,120 compatible old-template/origin combinations at each target. It prunes first with 33 and then with the maximum row, line, and point loads of the hole board, before optimizing feasible survivors. These are upper bounds on new hits, so no discarded combination can beat the incumbent.

- At N−2 an optimizer has shifts (40,6) and spare phases (0,4) of orders 40 and 80. Its new minus rows are 257:7, 97:15, 673:47, 394783681:78, 46908728641:198. The old spare filters leave 46 holes, hence 92 lifted cells; the row DP covers 22 of them.
- At N+4 use the same template with shifts (40,12) and spare phases (7,5). The old spare filters leave 59 holes, hence 118 lifted cells; the row DP covers 21. The projected upper bound alone rules out improving 97 across the full old-template scan.

## Replay

Run the first part of [Hadamard's 19-guard replay](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) to obtain R (up to, but not including, const S), then append:
```js
const all="3 3 5 5 7 11 13 17 31 41 61 97 151 193 241 257 331 673 1321 23041 61681 65537 414721 22253377 394783681 4278255361 4562284561 46908728641 44479210368001 14768784307009061644318236958041601".split(" ").map(BigInt);
if(all.reduce((a,b)=>a*b,1n)!==(1n<<480n)-1n)throw Error("factor table");
const ord=p=>{let r=2n%p,d=1;while(r!==1n&&d<=480){r=r*2n%p;d++;}return d;};
const orders=[...new Set(all)].map(ord).filter(d=>240%d!==0).sort((a,b)=>a-b);
if(String(orders)!=="32,96,96,160,160,480,480")throw Error(orders);
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const bank=[...A.map(g=>g.slice(0,2)),[61681,40],...B];
const ok=(a,s,e)=>a.some(g=>e%g[1]===g[2+s]);
const cells=Array.from({length:480},(_,i)=>[i%240,i>=240?1:0]);
const F=cells.filter(([e,s])=>!ok(A,s,e));
const X=R.map(z=>z.rows.filter(g=>g[0]!==61681));
const check=x=>{if(!x)throw Error("assertion")};
check(X.length===24);
const mod=(a,p)=>(a%p+p)%p;

const pop=new Uint8Array(32768);for(let x=1;x<pop.length;x++)pop[x]=pop[x>>1]+(x&1);
const factors=[[0,1],[1,3],[1,3],[1,3]];
const counts=Array.from({length:54},(_,k)=>[Math.floor(k/27),Math.floor(k/9)%3,Math.floor(k/3)%3,k%3]);
const lines=Object.fromEntries([3,5].map(d=>[d,Array.from({length:d},(_,j)=>Array.from({length:15},(_,i)=>i%d===j?1<<i:0).reduce((a,b)=>a|b,0))]));const line=(d,j)=>lines[d][j];
const subsets=d=>Array.from({length:1<<d},(_,m)=>m).filter(m=>pop[m]<=2).map(m=>[pop[m],Array.from({length:d},(_,i)=>m>>i&1?line(d,i):0).reduce((a,b)=>a|b,0)]);
const L3=subsets(3),L5=subsets(5), local=new Map, cache=new Map;
const trans=counts.map(a=>counts.map((b,k)=>a[0]+b[0]<=1&&a[1]+b[1]<=2&&a[2]+b[2]<=2&&a[3]+b[3]<=2));
function opts(x){
 if(local.has(x))return local.get(x);
 const n=pop[x],V=new Int8Array(54).fill(-1);V[0]=0;V[27]=n;
 for(const [i,a] of L3)for(const [j,b] of L5){
  const v=pop[x&(a|b)];
  for(let k=0;k<=2;k++){const z=9*i+3*j+k;V[z]=Math.max(V[z],Math.min(n,v+k));}
 }
 const out=[];
 for(let j=0;j<V.length;j++)if(V[j]>0&&!counts.some((a,i)=>i!==j&&V[i]>=V[j]&&a.every((p,t)=>p<=counts[j][t])))out.push([j,V[j]]);
 local.set(x,out);return out;
}
function gain(rows){
 const m=rows.filter(Boolean).sort((a,b)=>a-b),key=m.join();if(cache.has(key))return cache.get(key);
 let D=new Int8Array(54).fill(-1);D[0]=0;
 for(const x of m)for(let twice=0;twice<2;twice++){
  const E=D.slice(),o=opts(x);
  for(let i=0;i<54;i++)if(D[i]>=0)for(const [j,v] of o)if(trans[i][j])E[i+j]=Math.max(E[i+j],D[i]+v);
  D=E;
 }
 const g=Math.max(...D);cache.set(key,g);return g;
}
function capacity(rows){let a=0,b=0,c=0;for(const x of rows){a=Math.max(a,pop[x]);for(let i=0;i<3;i++)b=Math.max(b,pop[x&line(3,i)]);for(let i=0;i<5;i++)c=Math.max(c,pop[x&line(5,i)]);}return a+2*b+2*c+2;}
function bestFor(t){
 let best=t===-2?71:97, winner=null, examined=0, parts=0, survivors=0, stopCount=0;
 for(const [ti,a] of X.entries()){
  const sub=[1,0].map(s=>a.filter((g,j)=>cells.some(([e,k])=>k===s&&ok([g],s,e)&&!ok(a.filter((_,i)=>i!==j),s,e))));
  const free=bank.filter(([q])=>!a.some(g=>g[0]===q)).map(g=>g[1]).sort((a,b)=>a-b),D=free[1];
  const M=sub.map((rows,j)=>Array.from({length:j?48:240},(_,s)=>{
   const z=new Uint8Array(240);
   for(const g of rows){
    const p=BigInt(g[0]),d=g[1],q=mod((1n<<BigInt((g[3-j]+s)%d))+BigInt(t-2*j),p);
    for(let r=0,v=1n;r<d;r++,v=v*2n%p)if(v===q){for(let e=r;e<240;e+=d)z[e]=1;break;}
   }return z;
  }));
  for(let x=0;x<240;x+=2)for(let y=0;y<48;y+=2){
   stopCount++;
   const C=new Uint8Array(40),E=new Uint8Array(D),baseH=[];let raw=0;
   for(let e=0;e<240;e++)if(!(M[0][x][e]||M[1][y][e])){raw++;baseH.push(e);C[e%40]++;E[e%D]++;}
   const sort=Array.from({length:40},(_,i)=>i).sort((r,s)=>C[s]-C[r]);let extra=0;
   for(let j=0;j<D;j++)extra=Math.max(extra,E[j]+C[sort[j%40===sort[0]?1:0]]);
   if(2*(raw-extra)-33>=best)continue;
   const unc=new Uint16Array(16);for(const e of baseH)unc[e%16]|=1<<(e%15);
   const cap=capacity(unc);if(2*(raw-extra)-cap>=best)continue;
   parts++;
   for(let r=0;r<40;r++)for(let j=0;j<D;j++){
    if(j%40===r||2*(raw-C[r]-E[j])-cap>=best)continue;
    examined++;
    const H=baseH.filter(e=>e%40!==r&&e%D!==j);
    const rows=new Uint16Array(16);for(const e of H)rows[e%16]|=1<<(e%15);
    const ub=capacity(rows);
    if(2*H.length-ub>=best)continue;
    survivors++;const z=gain([...rows]),value=2*H.length-z;
    if(value<best){best=value;winner={ti,x,y,r,j,D,raw,h:H.length,z};}
   }
  }
 }
 return {t,best,winner,examined,survivors,parts,stopCount,rows:local.size,patterns:cache.size};
}


for(const [t,x,y,r,j] of [[-2,10,16,9,4],[4,40,12,7,5]]){
const a=X.find(z=>z.some(([p,d,r])=>p===394783681&&r===78)&&z.some(([p,d,r])=>p===46908728641&&r===198)&&z.some(([p,d,r])=>p===97&&r===15));
const sub=[1,0].map(s=>a.filter((g,j)=>cells.some(([e,k])=>k===s&&ok([g],s,e)&&!ok(a.filter((_,i)=>i!==j),s,e))));
const hole=[];for(let ee=0;ee<240;ee++){
 if(ee%40===r||ee%80===j)continue;
 if(sub.some((g,i)=>g.some(([p,d,r,s])=>{const pp=BigInt(p),target=mod((1n<<BigInt(((i?r:s)+(i?y:x))%d))+BigInt(t-2*i),pp);return (1n<<BigInt(ee%d))%pp===target;})))continue;
 hole.push(ee);
}
const rows=new Uint16Array(16);for(const h of hole)rows[h%16]|=1<<(h%15);
if(hole.length!==(t===-2?46:59)||gain([...rows])!==21)throw Error("seed");
}

const r=[bestFor(-2),bestFor(4)];
if(r[0].best!==70||r[1].best!==97||r.some(x=>x.stopCount!==69120))throw Error(r);
```
