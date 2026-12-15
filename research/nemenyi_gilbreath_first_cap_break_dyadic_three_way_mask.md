# Three dyadic lifts must cooperate to hide the first cap-four break

At depth 161 the [first cap-four and cap-six breakers](https://github.com/eliottcassidy2000/math/blob/c2469e9a70b25afb95d94de63ce0f9b876867a61/research/gilbreath-first-eight-million-frontier-overlapping-cones.md) have raw heights 6 and 8. Their starting primes are 93,685,321 and 93,685,357, four positions apart, and they finish at ranks 5,418,139 and 5,418,143 respectively. Here heights below are divided by two, and the prime row is depth zero.

Inspect just the two four-cell inputs at depth 158:
```
(1,1,0,5)     (5,1,1,9)
```
Give each cone the local bound 9 and its ordered residues modulo 8 on divided heights. This is a product envelope; alternatives are not claimed to arise from another consecutive-prime tape. In the first cone let u,v,w be the three possible +8 lifts, in left-to-right order. The eight apex values are
```
bitmask  0 1 2 3 4 5 6 7
apex    3 3 3 5 3 3 5 1
```
Thus testing *all* single and double changes misses the only false negative. The second cone stays at apex 4 on all eight lifts. The first cone's threshold test is exactly NOT(u AND v AND w), so the genuine reference needs one exact coordinate beyond the residues: any one of the three variable sites. Deciding the threshold on **all** named completions needs three arbitrary fixed binary XORs. A rank-deficient bank identifies the single failing cube point with at least one passing point. One Boolean OR of the three complementary bits would also decide it, but this is a different read model. For exact height rather than threshold, the table must not be replaced by the clause.

## Infinite family, with no finite search

Let m be an even positive integer, and let 0<a<m/4 be an integer. Fold three times from
```
(a + m*u, a + m*v, m*w, m/2 + a).
```
The cap m+a and ordered residues modulo m give exactly the eight choices. Their apices in the same mask order are
```
m/2-a, m/2-a, m/2-a, m/2+a,
m/2-a, m/2-a, m/2+a, |m/2-3a|.
```
This follows by taking the three adjacent differences twice and comparing the final pair; the inequalities a<m/4 fix the middle signs. The last value alone is below m/2-a. With m any power of two at least 8 this is a uniform higher-bit obstruction: vanishing of all single and paired sensitivity at a reference does not certify a cap-breaking apex on the residue fiber.

## Exact local coordinate budgets

For each depth give the smallest numerical bound C containing the genuine two-window packet (no extra order or shared-source constraints), and give all residues of the packet modulo q. Ask for the least number of **exact coordinate reads** sufficient to certify both original thresholds 3 and 4 on the supplied reference. Keep the overlap as one named coordinate. This is separate from certifying that C holds in a prime array.

| Depth | C | Extra reads with mod 4 | Extra reads with mod 8 |
|---:|---:|---:|---:|
| 153 | 12 | 11 | 8 |
| 154 | 12 | 11 | 6 |
| 155 | 10 | 10 | 5 |
| 156 | 10 | 9 | 4 |
| 157 | 10 | 7 | 4 |
| 158 | 9 | 8 | 1 |
| 159 | 8 | 4 | 0 |
| 160 | 8 | 4 | 0 |

To replay, for each residue completion mark the set of changed positions if either apex drops below threshold. A read set works precisely when it meets all marked sets. The subset-OR transform below checks that criterion. At depth 158 the mod-8 price drops to one not because the lift is unique, but because the bad set forces a three-way coincidence. At depth 159 both window thresholds are already fixed by mod 8. In contrast the earlier shared source can still need exact magnitude marks. This only probes the two obstructing cones and proves no global handoff.

```js
const lo=93685321,hi=93688303;
const root=Math.floor(Math.sqrt(hi)),small=new Uint8Array(root+1),seg=new Uint8Array(hi-lo+1);
for(let p=2;p<=root;p++)if(!small[p]){
 for(let j=p*p;j<=root;j+=p)small[j]=1;
 for(let j=Math.max(p*p,Math.ceil(lo/p)*p);j<=hi;j+=p)seg[j-lo]=1;
}
const primes=[];for(let n=lo;n<=hi;n++)if(!seg[n-lo])primes.push(n);
if(primes[4]!==93685357||primes.length!==166||primes[161]!==93688193||primes[165]!==hi)throw Error("addresses");
let row=primes.slice(1).map((x,i)=>(x-primes[i])/2);
function audit(v,h,C,q){
 const n=v.length, work=Array(n), w=Array(h+1), bad=[new Uint8Array(1<<n),new Uint8Array(1<<n),new Uint8Array(1<<n)];
 let tested=0;
 function apex(s){for(let j=0;j<=h;j++)w[j]=work[s+j];for(let d=h;d>0;d--)for(let j=0;j<d;j++) w[j]=Math.abs(w[j+1]-w[j]);return w[0];}
 function visit(i,mask){
   if(i===n){tested++;const a=apex(0)<3,b=apex(4)<4;if(a)bad[0][mask]=1;if(b)bad[1][mask]=1;if(a||b)bad[2][mask]=1;return;}
   for(let j=v[i]%q;j<=C;j+=q){work[i]=j;visit(i+1,mask|(j!==v[i]?1<<i:0));}
 }
 visit(0,0);
 return {tested,cuts:bad.map(U=>{
  for(let s=1;s<U.length;s*=2)for(let m=0;m<U.length;m++)if(m&s)U[m]|=U[m^s];
  let min=n+1,hits=[];
  for(let m=0;m<U.length;m++)if(!U[(U.length-1)^m]){
   const Ix=[];for(let i=0;i<n;i++)if((m>>i)&1)Ix.push(i);
   if(Ix.length<min){min=Ix.length;hits=[];}if(Ix.length===min)hits.push(Ix);
  }
  return {min,hits};})};
}
const want=[[11,8],[11,6],[10,5],[9,4],[7,4],[8,1],[4,0],[4,0]];
for(let d=1;d<=160;d++){
 if(d>=153){
  const h=161-d,C=Math.max(...row),ms=[4,8].map(q=>audit(row,h,C,q).cuts[2].min);
  if(ms.join()!==want[d-153].join())throw Error("bad budget at "+d);
  console.log({d,row,C,ms});
 }
 row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
}
if(row.join()!=="3,1,1,0,4")throw Error("bad apices");
```
