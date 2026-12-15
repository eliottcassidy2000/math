# The 282-gap local return from only two absolute labels

**FINITE-EXACT.** The [30-cell local return guard](https://github.com/eliottcassidy2000/math/blob/21b2dafc8fe6e33ab618a61ee18dfd10a0b3b284/research/gilbreath_282_gap_exact_local_guard_and_two_marks.md) survives without any supplied folded heights, even if the two endpoints of the 282 gap are no longer fixed. On the actual source window of 269 consecutive primes at offsets −22 through +246 about 436273291, retain just:

- the two outer labels 436272569 and 436278313;
- the ordered residue word modulo 64;
- strict increase and exclusion of multiples of 3 or 5.

There are **3,648** ordered integer lifts. They give exactly **two** depth-235 rows on offsets +213 through +246. Both rows satisfy every contained comparison of the original four-plateau guard, with cutoff 1 at +220, 2 at +222…+223 and +226…+228, and 10 at +232…+240. In particular **no +220 or +224 height check is needed on this arithmetic family**, even though the larger independent-height envelope needs both. The alternate row changes both of those heights to (2,0), but it changes the surrounding cells jointly rather than pretending the two edits are independent.

| Central raw gap | Lifts | Depth-235 row |
|---:|---:|:---|
| 26 | 1,536 | alternate |
| 90 | 1,920 | alternate |
| 154 | 96 | alternate |
| 218 | 48 | alternate |
| 282 | 48 | actual |

The eight coordinates which differ, in order +220,+222,+224,+226,+228,+230,+232,+234, are (6,8,4,6,6,4,12,14) on the actual row and (2,0,0,2,2,0,0,2) on the alternate. All other coordinates agree. One bit, whether the marked raw gap exceeds 218, recovers the exact row if desired; it is not used to certify the guard. For a minimal-support hostile witness to exact reconstruction, change only the label 436273291 to 436273099: the residues, outer endpoints, strict order and small-prime tests survive, the gap becomes 90, and the alternate row results. The altered tape is synthetic.

## Keeping the two inner endpoints instead

Keeping the two actual endpoints of the marked gap as additional anchors and reading mod 84 eliminates the need for the 3 and 5 exclusions **even for the guard**. The left segment has zero slack; the right segment distributes two units among 246 gaps. The resulting `binom(247,2)=30381` lifts project to five depth-235 rows, with multiplicities 2, 13, 200, 6,722 and 23,444. All five pass the same 30-cell local guard.

For *exact* depth-235 recovery in this second chart, the four mod-five exclusions at raw offsets +27,+30,+32,+43 leave 33 lifts and suffice. All four are necessary among arbitrary banks of named mod-five exclusions in this chart: each has a separate wrong-row witness divisible by five at precisely that one slot. This gives a trade between raw endpoint information, moduli, and what the decoder is required to recover. It complements the [four-anchor mod-64 exact recovery](https://github.com/eliottcassidy2000/math/blob/89a04a1e708e9fbc7facbc1cf5456beb729646fc/research/gilbreath_282_guard_mod64_two_wheel_exclusions.md), not an improvement to its exact-recovery result under the same data.

## Why the enumeration is exhaustive

Use the [least-positive lift construction](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md): sum least-positive prescribed gap residues from the known left label to obtain a reference word r. An increasing lift is uniquely x_i=r_i+M k_i, with a nondecreasing k from zero to the prescribed terminal slack. Suffix feasibility is a running OR behind the wheel filter; every feasible path is emitted once. The guard uses ending coordinates: at (j,d), with d relative to 235, test d between G(j) and max(G(j),G(j−1)). The replay tests exactly the cells with source intervals inside the 34-entry row. The rank census and the remaining shallow baseline are separate. Neither residue certificate is a uniform bound or a proof of Gilbreath.

Save as a `.cjs` file and run with Node. Add `--preserve-gap` for the second chart and sharpness witnesses.

```js
const {deepStrictEqual:eq,ok}=require("node:assert/strict");
const P=436273291,L=P-3000,U=P+6500,composite=new Uint8Array(U-L+1),primes=[];
for(let q=2;q*q<=U;q++){
 let prime=true;
 for(let d=2;d*d<=q;d++)if(q%d===0){prime=false;break;}
 if(prime)for(let x=Math.max(q*q,Math.ceil(L/q)*q);x<=U;x+=q)composite[x-L]=1;
}
for(let x=L;x<=U;x++)if(!composite[x-L])primes.push(x);
const h=22,j=primes.indexOf(P),A=primes.slice(j-h,j+247);
eq([A.length,A[0],A[h-1],A[h],A.at(-1)],[269,436272569,436273009,436273291,436278313]);
function* lifts(T,M,wheel){
 const n=T.length-1,r=[T[0]];
 for(let i=1;i<=n;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[n]-r[n])/M;
 ok(Number.isInteger(K)&&K>=0);
 const s=Array.from({length:n+1},()=>Array(K+1).fill(false));s[n][K]=true;
 for(let i=n-1;i>=0;i--){
   let suffix=false;
   for(let k=K;k>=0;k--){
     suffix=suffix||s[i+1][k];s[i][k]=suffix&&wheel.every(q=>(r[i]+M*k)%q!==0);
   }
 }
 function* walk(i,k,b){
   if(i>n){yield b.slice();return;}
   for(let v=k;v<=K;v++)if(s[i][v]){b.push(r[i]+M*v);yield* walk(i+1,v,b);b.pop();}
 }
 yield* walk(1,0,[T[0]]);
}
function fold(x,n){for(let i=1;i<n;i++)x[i-1]=Math.abs(x[i]-x[i-1]);}
const a=[Int32Array.from(A)];
for(let d=1;d<=235;d++){const x=a.at(-1).slice();fold(x,A.length-d+1);a.push(x);}
function same(x,y,n){for(let i=0;i<n;i++)if(x[i]!==y[i])return false;return true;}
function row(T){
 const x=Int32Array.from(T);let d=0;
 while(d<235&&!same(x,a[d],A.length-d)){fold(x,A.length-d);d++;}
 return Array.from((d<235?a[235]:x).slice(0,34));
}
const G=j=>j===220?1:j>=222&&j<=223?2:j>=226&&j<=228?2:j>=232&&j<=240?10:0;
function guard(y){
 const v=Int32Array.from(y);
 for(let d=0;d<34;d++){
   for(let i=0;i<34-d;i++){const j=213+d+i;if(d>=G(j)&&d<=Math.max(G(j),G(j-1)))ok(v[i]<=4);}
   fold(v,34-d);
 }
}
const hot=row(A), cold=hot.slice();
for(const [k,v] of [[220,2],[222,0],[224,0],[226,2],[228,2],[230,0],[232,0],[234,2]])cold[k-213]=v;
guard(hot);guard(cold);
const byGap=new Map(), rows=new Map();
for(const T of lifts(A,64,[3,5])){
 const y=row(T),gap=T[h]-T[h-1];
 eq(y,gap===282?hot:cold);
 byGap.set(gap,1+(byGap.get(gap)??0));rows.set(y.join(","),1+(rows.get(y.join(","))??0));
}
eq([...byGap].sort((x,y)=>x[0]-y[0]),[[26,1536],[90,1920],[154,96],[218,48],[282,48]]);
eq([...rows.values()].sort((x,y)=>x-y),[48,3600]);
const H=A.slice();H[h]-=192;
ok(H.every((x,i)=>(x-A[i])%64===0&&x%3!==0&&x%5!==0&&(!i||x>H[i-1])));
eq(row(H),cold);
console.log("mod 64: 3648 lifts, two passing rows; peak > 218 selects the actual row");
if(process.argv.includes("--preserve-gap")){
 const ls=[...lifts(A.slice(0,h),84,[])];
 eq(ls.length,1);
 const seen=new Map(),reject=new Set(),marked=[27,30,32,43];let named=0;
 for(const R of lifts(A.slice(h),84,[])){
   const y=row(ls[0].concat(R)),key=y.join(",");
   if(!seen.has(key))guard(y);
   seen.set(key,1+(seen.get(key)??0));
   const Z=R.flatMap((v,i)=>v%5===0?[i]:[]);
   if(marked.every(i=>!Z.includes(i))){named++;eq(y,hot);}
   if(key!==hot.join(",")&&Z.length===1)reject.add(Z[0]);
 }
 eq([...seen.values()].sort((x,y)=>x-y),[2,13,200,6722,23444]);
 eq([...reject].sort((x,y)=>x-y),marked);
 eq(named,33);
 console.log("mod 84: all 30381 lifts pass; named mod-five checks for exact recovery:",marked,named);
}
```
