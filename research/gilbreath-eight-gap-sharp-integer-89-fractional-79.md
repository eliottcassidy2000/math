# Eight prescribed gaps: sharp CRT caps 89 and 79

At the least locally admissible half-gap shift 12 the marked offsets are 0, 24, 52, 90, 130, 154, 214, 238, 262. Of the even offsets there are 123 unmarked interior positions. For one odd CRT start, the smallest largest divisor needed to clear them all is **89**. For the fractional relaxation, where each prime has one unit of total weight to distribute over its legal residue classes, the exact cap is **79**.

The witness is the odd start class **8210236955500400079810833569030039 modulo 23768741896345550770650537601358310**. It clears every unmarked offset (odd ones by 2) and preserves all nine marked endpoints. This proves a composite interior, not a nine-prime run. Infinitely many such consecutive-prime packets follow conditionally from Dickson's conjecture: each prime dividing the modulus misses all marks, and all other primes exceed the number of marked linear forms. This is the next packed CRT case after the [seven-gap fractional margin](https://github.com/eliottcassidy2000/math/blob/250c49900afa1c33edbcc87a54b085da485bc554/research/gilbreath-seven-gap-fractional-crt-margin-2093-over-2091.md) at shift 6.

### Proof and replay

At cap 73, weigh the positions by the integer vector below of total 3903. In each prime bucket the maximum legal covered weight bounds any mixture; the maxima sum to 3892. At 79 the listed votes use at most 700 tickets per prime and give at least 700 to each interior position.

For cap 83, search one residue at a time. The remaining prime-wise maxima on uncovered sites give an upper bound; any single choice losing more than the excess over required coverage is impossible. If the remaining viable options miss a site, prune. Otherwise branch on the fewest choices. Empty choices need not be considered because adding any legal nonempty class cannot hurt. The search terminates false in 1,255 nodes. The witness at 89 proves sharpness.

```js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89],E=[0,24,52,90,130,154,214,238,262];
const X=Array.from({length:130},(_,i)=>2*i+2).filter(x=>!E.includes(x));
const w=[0,53,0,0,47,24,0,0,57,0,51,0,59,45,0,54,0,12,61,70,0,0,58,0,58,0,61,63,6,69,16,0,68,70,0,13,51,0,59,77,0,75,0,44,0,0,81,63,0,0,90,0,76,71,0,82,77,0,57,5,0,102,0,0,82,1,53,91,0,56,86,0,0,0,51,86,0,0,88,0,63,81,0,57,87,0,30,13,0,49,81,0,0,74,3,44,74,0,54,42,0,0,0,56,69,0,0,71,0,38,62,0,68,0,44,0,0,0,60,0,0,64,0], v=[0,46,0,0,46,15,0,0,47,0,50,0,53,52,0,53,0,9,57,59,0,0,61,0,59,0,61,64,22,65,27,0,65,68,0,29,64,0,68,76,0,72,0,59,0,0,74,76,0,0,88,0,77,81,0,79,84,0,70,24,0,96,0,22,91,3,54,91,0,55,88,0,0,0,54,84,0,0,85,0,49,82,0,48,82,0,18,29,0,40,77,0,0,74,14,37,70,0,36,66,0,0,0,36,67,0,0,67,0,32,61,0,62,0,24,0,0,0,55,0,0,57,0];
const tickets=[[3,2,700],[5,1,700],[7,1,238],[7,2,169],[7,5,293],[11,1,379],[11,3,79],[11,4,57],[11,6,144],[11,10,41],[13,1,17],[13,3,216],[13,5,5],[13,7,284],[13,8,107],[13,9,38],[13,10,33],[17,2,1],[17,3,2],[17,4,10],[17,6,315],[17,8,2],[17,12,2],[17,13,36],[17,14,329],[17,16,3],[19,1,2],[19,3,9],[19,4,5],[19,6,1],[19,8,2],[19,11,192],[19,12,8],[19,13,168],[19,18,313],[23,2,2],[23,3,7],[23,5,1],[23,10,377],[23,12,10],[23,13,1],[23,14,5],[23,17,8],[23,18,5],[23,19,106],[23,20,6],[23,22,172],[29,2,314],[29,4,31],[29,5,4],[29,12,4],[29,16,2],[29,18,7],[29,20,1],[29,25,291],[29,26,46],[31,2,1],[31,4,19],[31,7,4],[31,8,12],[31,9,1],[31,10,68],[31,17,274],[31,18,152],[31,22,11],[31,23,25],[31,27,133],[37,1,1],[37,7,119],[37,10,106],[37,12,1],[37,14,49],[37,20,4],[37,21,220],[37,26,13],[37,30,149],[37,33,36],[37,34,2],[41,1,2],[41,2,2],[41,4,389],[41,6,6],[41,10,4],[41,12,43],[41,14,1],[41,15,51],[41,17,6],[41,20,10],[41,23,9],[41,26,40],[41,28,61],[41,37,4],[41,38,44],[41,39,28],[43,2,417],[43,3,1],[43,15,45],[43,19,5],[43,21,23],[43,26,20],[43,28,3],[43,32,121],[43,38,9],[43,39,56],[47,1,1],[47,4,79],[47,7,14],[47,9,16],[47,10,1],[47,14,179],[47,18,50],[47,20,47],[47,31,2],[47,34,1],[47,37,306],[47,38,2],[47,40,2],[53,1,4],[53,4,1],[53,8,227],[53,12,9],[53,18,45],[53,19,8],[53,28,2],[53,31,203],[53,32,110],[53,38,10],[53,42,77],[53,49,4],[59,1,156],[59,4,7],[59,6,1],[59,13,22],[59,14,1],[59,18,1],[59,22,25],[59,25,31],[59,42,252],[59,43,155],[59,54,48],[59,55,1],[61,2,1],[61,4,2],[61,6,1],[61,9,330],[61,10,103],[61,12,1],[61,14,2],[61,16,1],[61,22,21],[61,27,2],[61,28,40],[61,39,1],[61,40,34],[61,51,5],[61,57,116],[61,58,40],[67,1,1],[67,3,11],[67,16,1],[67,21,86],[67,27,3],[67,28,229],[67,33,2],[67,34,81],[67,40,9],[67,58,19],[67,64,258],[71,2,1],[71,7,95],[71,18,142],[71,30,178],[71,31,88],[71,42,55],[71,48,16],[71,60,123],[71,61,2],[73,1,1],[73,9,31],[73,15,4],[73,21,1],[73,22,95],[73,28,241],[73,34,93],[73,39,231],[73,46,1],[73,64,2],[79,2,1],[79,3,9],[79,4,125],[79,10,1],[79,21,108],[79,22,119],[79,34,59],[79,40,42],[79,64,143],[79,70,93]], R=[2,1,5,1,3,3,13,10,2,19,30,23,29,1,8,25,28,58,18,22,4,49,26];
const sum=a=>a.reduce((s,x)=>s+x,0);
const bucket=p=>Array.from({length:p},(_,r)=>({r,a:X.flatMap((x,i)=>x%p===r?[i]:[])}))
 .filter(({r,a})=>a.length&&E.every(x=>x%p!==r));
const check=(ok)=>{if(!ok)throw Error("certificate failed")};
check(X.length===123 && sum(w)===3903);
check(sum(P.filter(p=>p<=73).map(p=>Math.max(...bucket(p).map(({a})=>sum(a.map(i=>w[i]))))))===3892);
check(tickets.every(([p,r,n])=>P.includes(p)&&p<=79&&Number.isInteger(n)&&n>=0&&bucket(p).some(m=>m.r===r)));
check(P.every(p=>sum(tickets.filter(b=>b[0]===p).map(b=>b[2]))<=700));
check(X.every(x=>sum(tickets.filter(([p,r])=>x%p===r).map(b=>b[2]))>=700));
const start=8210236955500400079810833569030039n, M=23768741896345550770650537601358310n;
check(start%2n===1n && M===P.reduce((x,p)=>x*BigInt(p),2n));
check(P.every((p,j)=>bucket(p).some(m=>m.r===R[j])&&(start+BigInt(R[j]))%BigInt(p)===0n));
check(X.every(x=>P.some((p,j)=>x%p===R[j])));
const B=P.filter(p=>p<=83).map(bucket), d=new Uint8Array(X.length);
let nodes=0;
function cover(T,S,U){
 if(U===0)return true;
 nodes++;
 let max=0,lists=[],hits=new Uint8Array(X.length);
 for(let j=0;j<B.length;j++)if(S&(1<<j)){
  const L=B[j].map(({a},k)=>[sum(a.map(i=>d[i]?0:v[i])),k]).sort((a,b)=>b[0]-a[0]);
  max+=L[0][0];lists.push([j,L]);
 }
 if(max<T||!S)return false;
 let C=[],J=-1,n=Infinity;
 for(const [j,L] of lists){
  const A=L.filter(([s])=>L[0][0]-s<=max-T);
  if(A.length<n){n=A.length;J=j;C=A}
  for(const [,k] of A)for(const i of B[j][k].a)hits[i]++;
 }
 if(hits.some((h,i)=>!h&&!d[i]))return false;
 for(const [s,k] of C){
  const a=B[J][k].a,U1=a.filter(i=>!d[i]).length;
  for(const i of a)d[i]++;
  if(cover(T-s,S^(1<<J),U-U1))return true;
  for(const i of a)d[i]--;
 }
 return false;
}
check(!cover(sum(v),(1<<B.length)-1,X.length)&&nodes===1255);
```
