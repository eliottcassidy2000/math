# The 250-gap transfer: two outer anchors certify both local cap-four returns

**FINITE-EXACT.** The [250-gap donor](https://github.com/eliottcassidy2000/math/blob/2c77772c5328742000581afeee8da3bc36cf1c71/research/nemenyi_gilbreath_30m_exact_cap_entry_and_250_gap_intermediate_break.md) has a [12-cell return to depth 229 and an 11-cell return to depth 230](https://github.com/eliottcassidy2000/math/blob/9384a29b1197bcf427e8eebbafcd1ccb4e23cde3/research/heraclitus_gilbreath_248_endpoint_checksum_and_250_guard_frontier_20261215.md). The two-label calculation at the 282 gap transfers to **both** cap-four returns on the 250 fixture.

Use the 245 consecutive-prime slots −12…+232 relative to 387096383. Retain only their outer labels 387095897 and 387100991, their ordered residue word, and the indicated small-prime exclusions:

| Residue modulus | Exclude divisibility by | Admissible central gaps | Actual / already cap-two |
|---:|---|---|---:|
| 56 | 3, 5 | 82, 138, 250 | 96 / 1,248 |
| 84 | 5 | 82, 166, 250 | 15 / 420 |

In either chart there are just two **joint** pairs of rows: the actual depth-229 and depth-230 rows if the central gap is 250, or a pair of rows bounded by **two** otherwise. The actual row at 229 has exactly the known contained hot frontier, with final hot site at (+224,234). The alternate stays cold by the maximum bound for unsigned differences. So on this slice any valid cap-four return profile for the actual rows remains valid for all arithmetic lifts, in particular the one-plateau `+224…+229` with relative height 6 from depth 229 or 5 from depth 230. No magnitude, sign, or primality assumption on the unnamed labels is used. The full-prefix baseline is still a separate statement, and neither this fixture nor the larger [282-gap chart](https://github.com/eliottcassidy2000/math/blob/62c2f69787311c93095412e4b088d7f7bbcbf99e/research/gilbreath_282_guard_two_anchor_arithmetic_fiber_20261215.md) implies an eventual cap.

The enumeration uses least-positive successive gap representatives and the monotone integer quotient path between fixed endpoints. A nontrivial synthetic 84-lift moves only the central right label, from 387096383 to 387096299; this preserves the two exterior labels and wheel test, changes the marked gap to 166, and yields the cold branch. Save and execute the following block as a Node `.cjs` replay.

```js
const {deepStrictEqual:eq,ok}=require("node:assert/strict");
const P=387096383,L=P-8000,U=P+8000,composite=new Uint8Array(U-L+1),primes=[];
for(let q=2;q*q<=U;q++){
 let prime=true;
 for(let d=2;d*d<=q;d++)if(q%d===0){prime=false;break;}
 if(prime)for(let x=Math.max(q*q,Math.ceil(L/q)*q);x<=U;x+=q)composite[x-L]=1;
}
for(let x=L;x<=U;x++)if(!composite[x-L])primes.push(x);
const h=12,j=primes.indexOf(P),A=primes.slice(j-h,j+233);
eq([A.length,A[0],A[h-1],A[h],A.at(-1)],[245,387095897,387096133,387096383,387100991]);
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

function rows(T){
 const x=Int32Array.from(T);
 for(let d=0;d<229;d++)fold(x,T.length-d);
 const a=Array.from(x.slice(0,16));fold(x,16);
 return [a,Array.from(x.slice(0,15))];
}
const actual=rows(A), cold=[[0,0,0,0,2,2,0,2,0,2,2,2,0,2,2,2],[0,0,0,2,0,2,2,2,2,0,0,2,2,0,0]];
eq(actual,[[0,0,0,4,2,2,0,10,0,2,2,6,0,2,2,2],[0,0,4,2,0,2,10,10,2,0,4,6,2,0,0]]);
for(const [M,W,nonhot,hot,small] of [[56,[3,5],1248,96,138],[84,[5],420,15,166]]){
 let n=0,m=0;const H=new Set();
 for(const T of lifts(A,M,W)){
   const gap=T[h]-T[h-1];H.add(gap);
   if(gap>small){eq(gap,250);eq(rows(T),actual);m++;}
   else{eq(rows(T),cold);n++;}
 }
 eq([...H].sort((a,b)=>a-b),[82,small,250]);eq([n,m],[nonhot,hot]);
}
for(let i=0;i<2;i++){
 const y=actual[i];
 for(let t=0;t<y.length;t++){
   for(let k=0;k<y.length-t;k++){
     const j=217+i+t+k;
     const cut=k=>k>=224&&k<=229?6-i:0;
     if(t>=cut(j)&&t<=Math.max(cut(j),cut(j-1)))ok(y[k]<=4);
   }
   fold(y,y.length-t);
 }
}
console.log("both arithmetic charts certify both local cap-four returns");
```
