# Two-wrap feedback: six reads for any shore, seven to locate the scale

On [Cauchy's original 30-wrap placement](https://github.com/eliottcassidy2000/math/blob/b4b4af5a9d111a4ced3e68174320d2f07585464d/research/collatz-two-wrap-raw-petersen-scale-and-class-budgets.md), keep only products P<3M. Allow the actual 20 hidden tables, one lower and one upper at each named scale. The target depends on the *scale*, not on the choice between its two tables. Each physical query can be read only once. Distinct cells may have the same raw column. The exact adaptive costs on **both signed rails** are:

| Wrong cells allowed | Any one of the six marked pentagon splits | Locate the scale |
|---:|---:|---:|
| 1 | 6 | 7 |
| 2 | 9 | 10 |

Thus feedback reduces the one-error fixed costs 12/15 and 18 to 6 and 7 at the same aperture. This does not locate the choice between the two histories, and does not prove Collatz descent.

## Why twenty raw tables reduce to fourteen reusable query types

The full capped bank has 28 nonconstant twenty-word columns, but when restricted to the ten *lower* tables its set of nonconstant columns has only fourteen elements. This restricted game, with unlimited copies of every column, lower-bounds the original. For the upper bound, each of the same fourteen columns occurs on an open slope interval with that very column on both lower and upper tables. Take distinct squares near the middle of the interval. Its width grows linearly in M, so arbitrarily many fixed copies can be supplied as separate physical cells, all at radius <sqrt(3M), on either infinite root progression. Hence the ten-state adaptive problem is exactly equivalent to the full twenty-table game for these objectives.

Track three disjoint hypothesis sets x,y,z for least possible lie cost 0,1,2; omit z for one allowed lie. On reply 1 to mask m, the updates are x∩m, (y∩m)∪(x∖m), (z∩m)∪(y∖m). On reply 0 use the complementary mask. Remove higher-cost copies of any hypothesis already possible with fewer lies (equivalently, keep its cheapest witness). Stop when all surviving labels agree. Try each nonconstant mask and require both branches to succeed; a query constant on the surviving states can never improve the truthful branch. Unlimited copies here are physical copies, not re-reads of one cell.

The seven-read location lower bound for one lie also follows by counting: a depth-six padded tree would need ten disjoint sets of seven answer transcripts, more than 64. For other displayed lower bounds use the exact finite recursion below. The extra pruning rule for two lies with at most two queries remaining says that a still-clean hypothesis can match the truthful continuation of any opposite target. The rule only removes genuinely impossible states.

## Finite arithmetic and adaptive replay
```js
const F=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const D=242n, U=1023;
const MO=[1,17,25,57,313,377,379,378,362,366,358,326,454,198];
function columns(r){
 const M=BigInt(r===297?223017:148683)+D*1536n*100000n;
 const z=F.map(([a,b,d])=>[BigInt(a),BigInt(b),BigInt(r===297?d:12*(a-b)-d)]);
 const ord=z.map(([a,b,d])=>{
   if((a*M+d)%(1536n*b)!==BigInt(r)*b)throw Error("progression");
   return (a*M+d)/b;
 });
 const T=[[0n,0n],[3n*D,0n]];
 for(const [a,b,d] of z)for(const g of [0n,12n])for(const j of [1n,2n,3n]){
   if(D%b)throw Error("denominator");
   const A=j*a*D/b,B=j*(d+g*b)*D/b;
   if(A*M+B<=3n*D*M)T.push([A,B]);
 }
 T.sort((x,y)=>Number(x[0]-y[0]||x[1]-y[1]));
 const all=new Set(),low=new Set(),wide=new Set();
 function w(P,j){return ord.reduce((s,n,i)=>s|(Number(P/(n+BigInt(j))%2n)<<i),0);}
 for(let i=1;i<T.length;i++){
    const L=T[i-1],H=T[i],lo=(L[0]*M+L[1]+D-1n)/D,hi=(H[0]*M+H[1]+D-1n)/D;
    if(lo>=hi)continue;
    const x=w(lo,0),y=w(lo,12);
    if((x|(y<<10))!==0 && (x|(y<<10))!==1048575)all.add(x|(y<<10));
    if(x!==0&&x!==U)low.add(x);
    if(L[0]<H[0]){
      if(x!==y)throw Error("unexpected contrast in open slope interval");
      if(x!==0&&x!==U)wide.add(x);
    }
 }
 if(all.size!==28||wide.size!==14||low.size!==14||MO.some(x=>!wide.has(x)||!low.has(x)))throw Error("column enumeration");
}
columns(297);columns(1227);
const solve=(masks,A,e)=>{
let mem=new Map(),vis=0;const U=1023,done=z=>A===null?!(z&(z-1)):!(A&z)||!(z&(U^A));
function go(x,y,z,d){y&=~x;z&=~(x|y);const s=x|y|z;if(done(s))return true;if(!d)return false;if(e===2&&d<=2&&(A===null?(x&(s^x))||(x&(x-1)):((x&A)&&(s&~A))||((x&~A)&&(s&A))))return false;
const key=((x*1024+y)*1024+z)*32+d;if(mem.has(key))return !!mem.get(key);vis++;
for(const m of masks){const w=s&m,q=s&~m;if(!w||!q)continue;if(go(x&m,(y&m)|(x&~m),e===2?(z&m)|(y&~m):0,d-1)&&go(x&~m,(y&~m)|(x&m),e===2?(z&~m)|(y&m):0,d-1)){mem.set(key,m);return true;}}
mem.set(key,0);return false}
for(let d=0;d<=16;d++)if(go(U,0,0,d))return {d,vis};};
for(const e of [1,2])for(const A of [55,109,203,242,391,484,null]){
 const want=(e===1?6:9)+(A===null?1:0);
 if(solve(MO,A,e)?.d!==want)throw Error([A,e,want]);
}
```

For the arithmetic step, every affine change of slope before the cap is in this sweep. On the displayed roots, any difference of unequal slope is larger than the full intercept spread; the comparison of breakpoints therefore persists on the root progressions. This exact reduction is specific to the chosen layout and wrap cap. [Separation of raw parity versus contrast](https://github.com/eliottcassidy2000/abstract-structures/blob/a36a3e1764625ae25fbb48e220685ef34715e0ee/abstract-concepts/empty-flip-support-raw-class-votes.md).
