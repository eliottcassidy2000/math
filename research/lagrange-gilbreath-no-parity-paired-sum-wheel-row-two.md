# A pair sum and small-prime wheel can replace parity reads too

[Adaptive pair sums](https://github.com/eliottcassidy2000/math/blob/af87fc1e6f5ec10b9ea7b3ff0e0796e327afd10e/research/shannon-gilbreath-row110-adaptive-pair-sum-support-packing.md) and [row-two palette erasure](https://github.com/eliottcassidy2000/math/blob/90e665569204b3c4031bbe82d527da342a5fc9f3/research/nemenyi-gilbreath-row-two-erasure-bank-row110.md) have different observation models. Here a pair supplies **only its sum, with no individual parity or band**. Its left prime position is recoverable by prefix sums of the measured split pairs and measured individual gaps. Try every positive split whose implied midpoint is not excluded by a prime through 47. This requires no trial division beyond the fixed wheel, no test of actual adjacency, and no knowledge of which remaining midpoint is genuine.

On the 262,144-gap fixture, 50 marked pairs each leave exactly two possible splits. All 2^50 completions share the exact **entire row two**, hence row 110 and a binary row by 128. The first three raw gaps are retained, so the first two rows also pass the leading-wall test. The certificate is finite and counts 100 unread magnitudes under a different, more restrictive observation model than a bank of parity or band observations.

**Local rule.** At row two, the triple (a,b,c) gives ||a−b|−|b−c||. Enumerate all allowed assignments to the at most two measured pairs intersecting each triple. Within a pair the two coordinates must be complementary; across pairs choices are independent. Equal output for each triple is exactly equivalent to a common row two. A two-state path dynamic program finds a largest bank on any fixed disjoint alignment if this is the objective: state says whether a pair was kept exact or widened; compatibility of neighboring states is the joint check of the two triples across their seam. The reported row-two bank uses odd raw starts. Only nonsingleton options earn credit.

**Parity obstruction.** Changing the parity of the split changes both raw bits, hence the mod-2 perturbation at depth t has polynomial x^i(1+x)^(t+1), with indices understood as a reversed address if using left-forward row indexing. In particular, when the full cone fits in the untruncated row, its endpoint bits cannot both vanish. A mixed-parity pair cannot preserve the exact row; for these 50 pairs the retained arithmetic already forces a single parity, without reading it. The weaker lane-and-cap target can still permit mixed pair parities.

## Exact replay
The sieve supplies the observations in the test fixture. The verifier replaces each marked pair by its smallest admissible split before making any difference rows. It applies only the small-prime wheel to enumerate alternatives; it never consults hidden magnitudes after forming the sums.

```js
function replay(){
const N=262144, F=new Uint8Array(3700000),p=[];
for(let i=3;p.length<=N;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
const g=Int16Array.from(p.slice(1),(v,i)=>(v-p[i])/2), chosen=[2899,5713,6125,10639,14041,17733,18335,24577,26409,30863,31473,32175,32409,33109,56715,57303,57339,59013,69755,72927,84181,84435,88161,102909,110261,125631,126961,127269,130457,137829,144315,149793,149973,155007,155477,156203,160595,162867,166647,166757,185957,205367,210805,213085,221191,223039,226493,242097,244279,255563],S=new Map(chosen.map(i=>[i,g[i]+g[i+1]]));
const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], A=new Map();
let loc=3;
for(let i=0;i<N;i++){
 if(S.has(i)){const s=S.get(i), a=[];for(let x=1;x<s;x++)if(Q.every(q=>loc+2*x===q||(loc+2*x)%q))a.push(x);
 if(a.length<2)throw Error(i);
 A.set(i,a);g[i]=a[0];g[i+1]=s-a[0];loc+=2*s;i++;
 } else loc+=2*g[i];
}
if(loc!==3681151)throw Error(loc);
const d=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),v=(i)=> A.has(i)?A.get(i):A.has(i-1)?A.get(i-1).map(x=>S.get(i-1)-x):[g[i]];
for(let i=0;i<N-2;i++){
 const a=v(i),b=v(i+1),c=v(i+2), want=d(g[i],g[i+1],g[i+2]);
 for(let ia=0;ia<a.length;ia++)for(let ib=0;ib<b.length;ib++)for(let ic=0;ic<c.length;ic++){
 if((A.has(i)&&ia!==ib)||(A.has(i+1)&&ib!==ic))continue;
 if(d(a[ia],b[ib],c[ic])!==want)throw Error(i);
 }}
let row=g;
for(let t=0;t<=128;t++){if(row[0]>1||t===128&&row.some(v=>v>1)||t===110&&row.some((v,j)=>v>(j%2===1?1:2)))throw Error(t);row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));}
if([0,1,2].some(i=>A.has(i)))throw Error("wall entry");
return [chosen.length,Math.max(...Array.from(A.values(),a=>a.length)), Array.from(A.values(),a=>Math.log2(a.length)).reduce((a,b)=>a+b,0)];
}
if(replay().join()!=="50,2,50")throw Error("replay");
```
