# Exactly two sharp CRT classes for the first eight-gap packet

The [sharp-cap calculation](https://github.com/eliottcassidy2000/math/blob/b1b41eadf66b8d5e3395a08c57ab7e1378c5f23e/research/gilbreath-eight-gap-sharp-integer-89-fractional-79.md) gives 89 for an integer cover at half-gap shift 12, versus 79 fractionally. At the integer cap, there are **exactly two** odd start classes modulo the primorial through 89, and they are not independent products of two choices.

All 21 odd prime residues through 79 are pinned. Their common core leaves precisely the physical offsets **132 and 204** without divisors. The two sharp classes just swap the assignment of primes **83 and 89** to these positions.

| Divisor at 132 | Divisor at 204 | Least nonnegative start residue |
|---:|---:|---:|
| 83 | 89 | 8210236955500400079810833569030039 |
| 89 | 83 | 19967510935363218885274088529821059 |

The modulus is 23768741896345550770650537601358310. The common reduced class, before the last two guards, is 2025154014343491760268871444409 modulo 3217644767340672907899084554130. Any prime through 89 is indispensable as a bucket: in each of the two covers each prime has at least one private position, so a sub-bank omitting a prime cannot be extended to a full cover without making that bucket redundant. Parity is also required for clearing the odd offsets as stated.

## Exact search and why it counts classes

Use the weighted board from the sharp-cap computation, but branch on all 23 odd primes. At a search state each uncovered position still needs its weight delivered. The sum of the maximum uncovered weights of the unused prime buckets is an upper bound on the supply. A row losing more than the slack compared with its bucket maximum cannot occur in a full solution. If the surviving rows miss any remaining position, prune; otherwise branch on one bucket with the fewest choices. Every legal residue gives a nonempty mask on this board: in half-offsets the 131 consecutive positions from 0 to 130 contain a representative of every residue for every prime through 89, and a legal class cannot only hit marked endpoints. Branch all the way to an assigned prime residue vector, never stop early at coverage. The replay visits 85,084 nodes and certifies the two vectors; deterministic bucket choice makes every vector occur at most once.

## What this says about the prime search

The two classes have identical endpoint singular factors in the progression variable. At primes dividing the modulus the endpoints are all forced nonzero in either class. At any other prime the common slope is a unit, so changing the base translates the forbidden residues without changing their number. Thus under the fixed-nine-form prime-tuples asymptotic, each class has the same leading constant. That is not a primality certificate, and neither class is shown here to contain a nine-prime run. The two-class swap is a literal two-choice gluing, related in method to the [joint switch atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/joint-switch-legality), [guarded-computation single-start card](https://github.com/eliottcassidy2000/abstract-structures/blob/460cc4514b8d8a6e6436a6096c92ce9a8d20eb04/concepts/guarded-computation/crt-bucket-fractional-versus-single-start.md) and [marked endpoint register](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints).

```js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89],E=[0,24,52,90,130,154,214,238,262];
const X=Array.from({length:130},(_,i)=>2*i+2).filter(x=>!E.includes(x));
const w=[0,53,0,0,47,24,0,0,57,0,51,0,59,45,0,54,0,12,61,70,0,0,58,0,58,0,61,63,6,69,16,0,68,70,0,13,51,0,59,77,0,75,0,44,0,0,81,63,0,0,90,0,76,71,0,82,77,0,57,5,0,102,0,0,82,1,53,91,0,56,86,0,0,0,51,86,0,0,88,0,63,81,0,57,87,0,30,13,0,49,81,0,0,74,3,44,74,0,54,42,0,0,0,56,69,0,0,71,0,38,62,0,68,0,44,0,0,0,60,0,0,64,0], v=[0,46,0,0,46,15,0,0,47,0,50,0,53,52,0,53,0,9,57,59,0,0,61,0,59,0,61,64,22,65,27,0,65,68,0,29,64,0,68,76,0,72,0,59,0,0,74,76,0,0,88,0,77,81,0,79,84,0,70,24,0,96,0,22,91,3,54,91,0,55,88,0,0,0,54,84,0,0,85,0,49,82,0,48,82,0,18,29,0,40,77,0,0,74,14,37,70,0,36,66,0,0,0,36,67,0,0,67,0,32,61,0,62,0,24,0,0,0,55,0,0,57,0];
const sum=a=>a.reduce((s,x)=>s+x,0);
const bucket=p=>Array.from({length:p},(_,r)=>({r,a:X.flatMap((x,i)=>x%p===r?[i]:[])}))
 .filter(({r,a})=>a.length&&E.every(x=>x%p!==r));
const B=P.map(bucket), d=new Uint8Array(X.length),pick=new Array(P.length).fill(-1),sol=[];
let nodes=0;
function cover(T,S,U){
 nodes++;
 if(!S){if(!U)sol.push([...pick]);return;}
 let max=0,lists=[],hits=new Uint8Array(X.length);
 for(let j=0;j<B.length;j++)if(S&(1<<j)){
  const L=B[j].map(({a},k)=>[sum(a.map(i=>d[i]?0:v[i])),k]).sort((a,b)=>b[0]-a[0]);
  max+=L[0][0];lists.push([j,L]);
 }
 if(max<T)return;
 let C=[],J=-1,n=Infinity;
 for(const [j,L] of lists){
  const A=L.filter(([s])=>L[0][0]-s<=max-T);
  if(A.length<n){n=A.length;J=j;C=A}
  for(const [,k] of A)for(const i of B[j][k].a)hits[i]++;
 }
 if(hits.some((h,i)=>!h&&!d[i]))return;
 for(const [s,k] of C){
  const a=B[J][k].a,U1=a.filter(i=>!d[i]).length;
  for(const i of a)d[i]++;
  pick[J]=B[J][k].r;
  cover(T-s,S^(1<<J),U-U1);
  for(const i of a)d[i]--;
 }
}
cover(sum(v),(1<<B.length)-1,X.length);

const expected=[[2,1,5,1,3,3,13,10,2,19,30,23,29,1,8,25,28,58,18,22,4,49,26],[2,1,5,1,3,3,13,10,2,19,30,23,29,1,8,25,28,58,18,22,4,38,43]];
if(nodes!==85084||JSON.stringify(sol)!==JSON.stringify(expected))throw Error("sharp classes");
for(const R of sol)for(let j=0;j<P.length;j++){
 if(E.some(x=>x%P[j]===R[j])||!X.some(x=>x%P[j]===R[j]&&
  P.every((p,l)=>l===j||x%p!==R[l])))throw Error("nonessential bucket or illegal residue");
}
const residual=X.filter(x=>P.slice(0,-2).every((p,j)=>x%p!==sol[0][j]));
if(residual.join()!=="132,204")throw Error("core");
function showCRT(R){
 let x=1n,M=2n;
 for(let j=0;j<R.length;j++){
  const p=BigInt(P[j]);while((x+BigInt(R[j]))%p)x+=M;
  M*=p;
 }
 return [String(x),String(M)];
}
if(JSON.stringify(sol.map(showCRT))!=="[[\"8210236955500400079810833569030039\",\"23768741896345550770650537601358310\"],[\"19967510935363218885274088529821059\",\"23768741896345550770650537601358310\"]]")throw Error("CRT");

```
