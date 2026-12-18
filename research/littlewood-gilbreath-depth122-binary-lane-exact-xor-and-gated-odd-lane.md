# A binary lane survives arbitrary integer peaks: depth-122 prime census

Write D for the nonnegative absolute adjacent difference. Split an integer row into E_i=x_(2i) and O_i=x_(2i+1). If E is binary, every two rows of D give the following exact simultaneous update, up to the ends of the finite board:

    E'_i = E_i XOR E_(i+1)
    O'_i = |O_i − O_(i+1)| − 2·1{ E_(i+1)=1 and {O_i,O_(i+1)}={0,h}, h≥2 }.

Indeed for a,b≥0 and pivot c, the two-step difference is ||a−c|−|b−c||. It equals |a−b| except when c lies strictly between a and b, in which case it is |a+b−2c|. Binary a,b have no integer pivot strictly between them. With a binary pivot, the only strictly-between case is pivot 1 and endpoints 0,h≥2, giving h−2. Iterate. At offset 2r the left apex is exactly the Pascal XOR of the initial even-index lane at depth r, regardless of the heights on the odd lane. At offset 2r+1 it is |O_0(r)−E_0(r)|. This is the one-sided Rule-90 triangle for half the *integer* apices, not just a global reduction modulo two. The other half still needs the named subtraction gates.

## Actual-prime branch census

For windows of consecutive odd prime half-gaps through 100 million, scan 12 depth-122 entries at a time (134 consecutive primes per complete window). Among windows starting with cool then hot at the first two horizons, all 628 have **six binary entries at positions 0,2,4,6,8,10** in that row. So every one of those windows has six provably cool even horizons, using only six named bits for the test. Among the *odd* horizons after the initial spike, the four previously unreported cool counts at offsets 5,7,9,11 are 260,485,459,557; at offset 3 the count was 380. Exactly 187 stay cool at all ten horizons after the spike. The largest initial rebound has a depth-122 row beginning (1,24,0,23,1,0,1,0,1,16,1,14), from the window starting at prime 64,342,253. Its apices are (1,23,1,0,0,20,1,0,0,6,1,0).

The [prior 100-million recovery census](./gilbreath-depth122-recovery-two-branches-100m-census.md) distinguishes low and reflected branches at the next append. Here the new assertion is that the same low-value lane is present at six named addresses, and once present its later even apices are insulated from all the intermediate integer peaks. This complements the [longer first-return census](./gilbreath-actual-prime-cooling-first-returns-depth512.md): different starting depths need not have such a lane. Nothing here asserts the condition for arbitrarily long actual-prime blocks, or implies Gilbreath's conjecture on the border at prime 2.

```js
function scan(limit,W=12){
const C=new Uint8Array((limit>>1)+1),d=new Uint16Array(122+W),L=new Uint16Array(16),H=new Uint16Array(16),P=new Uint32Array(256);
for(let p=3;p*p<=limit;p+=2)if(!C[p>>1])for(let i=p*p;i<=limit;i+=2*p)C[i>>1]=1;
let last=0,n=-1,out={},max={};
for(let p=3;p<=limit;p+=2)if(!C[p>>1]){
 n++;P[n&255]=p;
 if(!last){last=p;continue;}let v=(p-last)/2;last=p;
 for(let j=0,jj=Math.min(n,d.length);j<jj;j++){const u=d[j];d[j]=v;v=Math.abs(v-u);}
 L[n&15]=d[122];
 if(n<122+W)continue;
 const t=n-W+1,A=L[t&15],B=L[(t+1)&15];if(A>1||B-A<2)continue;
 const ys=Array.from({length:W},(_,i)=>L[(t+i)&15]), apex=[A],hot=B-A;let row=ys.slice();
 for(let j=1;j<W;j++){for(let i=0;i<W-j;i++)row[i]=Math.abs(row[i+1]-row[i]);apex.push(row[0]);}
 const key=ys[2]>=B?"high":"low";let o=out[key]??={counts:Array(W).fill(0),run:{},signs:{},total:0,exact:{},fail:null};o.total++;let bad=ys.flatMap((v,i)=>i%2===0&&v>1?[i]:[]);o.nonbinary=o.nonbinary??Array(W).fill(0);for(let i of bad)o.nonbinary[i]++;if(bad.length&&!o.firstNonbinary)o.firstNonbinary={p,ys,apex};
 let signs="", run=0;for(let j=2;j<W;j++){if(apex[j]<=1){o.counts[j]++;if(j===2+run)run++;}signs+=(ys[j]>ys[j-1]?"+":ys[j]<ys[j-1]?"-":"0");}
 o.run[run]=(o.run[run]??0)+1;o.signs[signs.slice(0,3)]=(o.signs[signs.slice(0,3)]??0)+1;
 let k=String(apex[2])+String(apex[3]);o.exact[k]=(o.exact[k]??0)+1;
 if(apex[2]>1&&!o.fail)o.fail={t,p,ys,apex};
 if(!max[key]||max[key].hot<hot)max[key]={t,p,start:P[(t-123)&255],hot,ys,apex};
}return {out,max};}
console.log(JSON.stringify(scan(100000000)));
```
