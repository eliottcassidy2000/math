# The first 14 length-15 Collatz receipts are nonsquare; three longer repairs work

For the shortcut Collatz map, among the depth-64 dyadic cylinders that forbid 111 and have no drop on any lift through that horizon, exactly **14** get a whole-cylinder fresh smaller branch first at reverse length 15. Every length-15 witness for those cylinders is **7 mod 8 and 2 mod 3** throughout its cylinder. But after extending the *whole-cylinder inverse-integrality* search to length 32, exactly **three** of those 14 cylinders admit infinitely many lifts with a square smaller source. Their first square-admitting fresh word lengths are **24, 27 and 30**; all land at step 61. This is not a first raw square chord, a shared Pell mark on the forward seed, or a descent proof. Conditional words requiring an extra ternary restriction for inverse **integrality** are outside the claim; the square test itself may select lifts.

Motivated by [the cooling square pair](https://github.com/eliottcassidy2000/math/blob/b081f639668b14c47f5209fc8e592ed8cdc47fc0/research/ramanujan-collatz-double-square-at-second-cooling.md) and based on [the depth-64 census](https://github.com/eliottcassidy2000/math/blob/3387c99cb9991a9d784bbf7b71029bbcddfc4547/research/fermat-collatz-no-111-sharp-64-8-dyadic-ternary-fresh-join-census.md).

## Why the joint arithmetic test is exact

Write a seed as X+2^64 u, u≥0, with X its positive least representative. For a fixed forward landing and a fixed incoming word that is integral on the entire cylinder, the fresh source is Y+A u with A a positive 2,3-smooth integer. Therefore an admissible square exists iff Y is a square modulo A, tested independently at 2 and 3 with CRT. At p^e, either Y=0 modulo p^e, or its truncated valuation must be even and its unit part a square modulo p^(e−v). At p=2 the latter is exactly unit 1 mod 2^min(3,e−v); at 3 it is unit 1 mod 3. Any root q modulo A gives arbitrarily large nonnegative u=(q²−Y)/A by replacing q by q+jA. Thus the conclusion is an explicit infinite quadratic progression of seeds, not a separate modular alias.

For lengths through 32, a strict upslope could only certify seeds ≤12,984,178, whereas even the least depth-64 seed is 27,584,393,904,123. A strict downslope is strictly smaller above 842. These bounds follow from the exact a,M comparison in the earlier census, maximizing the same formulas with r≤32 (and checking the equality case directly). Hence the search may keep precisely the reverse intervals with a≤2^64 and y<X at the least representative. Even if an intermediate reverse word's coefficient exceeds 2^64, all possible continuations are retained unless using only odd steps for the entire remaining budget cannot bring it down. Freshness checks the first reverse edge, not the meeting time of arbitrary unmarked orbits.

## Winners

Reverse word is read from the landing back to the source, 0 for an even inverse. A root in the last column is modulo A. The first 15-step word types land at 58 or 61; their dual prime veto explains why repairing only the dyadic side cannot retain them.

| X | First length | Reverse word | Y | A | Root q |
|---:|---:|:---|---:|---:|---:|
| 13791270399842975739 | 24 | `001100101111111111111101` | 1049640992281176745 | 1403964840984182784 | 1250771602275068173 |
| 12980778509520601083 | 27 | `001100001111111111111111101` | 878182395435723433 | 1247968747541495808 | 49456959828125965 |
| 12068975132907929595 | 30 | `001100101111111111111110000101` | 6531972784157884401 | 9983749980331966464 | 559197338624476377 |

For the length-24 row, take q=1250771602275068173 and x=20555096274218459739784943173065768955. Iterating the shortcut 61 times from x and 24 times from q² gives the same landing 36125903192035261425129986088693683297, with different incoming predecessors. The square seed is smaller. The three progressions preserve their own dyadic addresses, not one common seed.

## Replay (exact JS)

```js
function run(H,R) {
 const p=[1n],q=[1n];for(let n=1;n<=H+R;n++){p.push(p.at(-1)*3n);q.push(q.at(-1)*2n);}
 let A=[{x:0n,c:0n,k:0,r:0,W:[],M:Array(R+1).fill(null)}];
 const out=[];
 const divFloor=(a,b)=>{let x=a/b;return a<0n&&a%b?x-1n:x;};
 for(let n=1;n<=H;n++){
  const B=[];for(const {x,c,k,r,M,W} of A)for(let bit=0;bit<2;bit++){
   if(bit&&r===2)continue;
   const K=k+bit,Q=q[n], P=p[K];if(P<=Q)continue;
   const v=(p[k]*x+c)/q[n-1];
   const X=x+q[n-1]*((v&1n)^BigInt(bit));
   const C=bit?3n*c+q[n-1]:c;
   const Y=(P*X+C)/Q, M2=M.slice(),WW=W.slice();
   function test(y,a,len,w){ 
    if(a>Q || (a===Q&&y>=X))return;
    // u indexes the lifted seed X+Q*u, and y+a*u is the alternate source.
    const pos=divFloor(-y,a)+1n;
    const smaller=a===Q?0n:divFloor(y-X,Q-a)+1n;
    const u=pos>smaller?(pos>0n?pos:0n):(smaller>0n?smaller:0n);
    const need=X+Q*u;
    if(len===15&&M2[14]===null)WW.push({n,w,X,Q,y,a});
    for(let j=len;j<=R;j++)if(M2[j]===null||M2[j]>need)M2[j]=need;
   }
   function walk(y,a,len,w) {
    test(y,a,len,w);
    if(len===R||M2[len]!==null&&M2[len]<=X)return;
    // a increases under even inversion and decreases under odd inversion.
    if((a<<BigInt(R-len))>q[R-len]*p[R-len]*Q) return;
    walk(y*2n,a*2n,len+1,w+'0');
    if(a%3n===0n&&y%3n===2n)walk((2n*y-1n)/3n,2n*a/3n,len+1,w+'1');
   }
   if(M2[1]===null||M2[1]>X){
    if(bit)walk(2n*Y,2n*P,1,'0');
    else if(P%3n===0n&&Y%3n===2n)walk((2n*Y-1n)/3n,2n*P/3n,1,'1');
   }
   B.push({x:X,c:C,k:K,r:bit?r+1:0,M:M2,W:WW});
  } A=B;
  if([12,27,30,40,50,64].includes(n)){
   const full=Array(R+1).fill(0), eventual=full.slice();
   for(const {x,M} of A)for(let j=1;j<=R;j++)if(M[j]!==null){eventual[j]++;if(x>=M[j])full[j]++;}
   out.push([n,A.length,full.slice(1),eventual.slice(1),A.reduce((x,y)=>x===null||y.x<x?y.x:x,null).toString()]);
  }
 }
 return A.filter(({x,M})=>M[14]===null&&M[15]!==null&&x>=M[15]);
}


 
function sr(y,A){
 for(const [p,allowed] of [[2n,[1n]],[3n,[1n]]]) {
 let k=0,u=A,v=0,z=y;while(u%p===0n){u/=p;k++;}while(v<k&&z%p===0n){z/=p;v++;}
 if(v===k)continue;if(v%2)return false;
 const m=p===2n?2n**BigInt(Math.min(3,k-v)):3n;
 if(z%m!==1n)return false;
 }return true;
}
function scan(X,R){
 const Q=2n**64n, p=[1n],q=[1n];for(let i=1;i<=R;i++){p.push(3n*p.at(-1));q.push(2n*q.at(-1));}
 let Y=X,A=Q,last=-1,best=null, cnt=0;
 for(let t=0;t<=64;t++) {
 const walk=(y,a,w)=>{
 const r=w.length;if(a>=Q&&a*q[R-r]>Q*p[R-r])return;
 if(r&&y<X&&a<=Q&&sr(y,a)){
  cnt++; if(!best||r<best.w.length)best={t,y,a,w};return;
 }
 if(r===R||best&&r>=best.w.length)return;
 if(w||last!==0)walk(2n*y,2n*a,w+'0');
 if((w||last!==1)&&a%3n===0n&&y%3n===2n)walk((2n*y-1n)/3n,2n*a/3n,w+'1');
 };
 walk(Y,A,'');
 last=Number(Y%2n);Y=last?(3n*Y+1n)/2n:Y/2n;A=last?3n*A/2n:A/2n;
 }return [X,best,cnt];
}

const found=run(64,15);
if(found.length!==14) throw Error("first length");
for(const {x,W} of found){
 if(W.length!==1)throw Error("word count");
 for(const {X,Q,y,a} of W){
  const Y=y+a*((x-X)/Q), A=a*(2n**64n/Q);
  if(Y%8n!==7n||Y%3n!==2n||A%24n!==0n)throw Error("short veto");
 }
}
const live=found.map(({x})=>scan(x,32)).filter(([,b])=>b);
if(live.map(([,b])=>b.w.length).sort((a,b)=>a-b).join()!=="24,27,30")
 throw Error("square census");
```
