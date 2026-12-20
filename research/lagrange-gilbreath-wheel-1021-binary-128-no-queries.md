# The 1,021-wheel already certifies a binary row, without deciding row 110

[Weil's exact row-110 result](https://github.com/eliottcassidy2000/math/blob/301831adc1d5fa518021902a8d57bb7aa3936966/research/weil-gilbreath-row110-zero-queries-sharp-wheel-1223.md) needs a modulus at least 1,223 for a zero-query exact seed. At 1,021 there is exactly one disputed component, and both branches are determined by the single half-gap at index 224,658. The questions **“is row 110 known?”** and **“will the array become binary?”** have different answers.

At 1,021, with **no exact gap queries, no seed parity, and no checkpoint or endpoint**, every compatible tape shares the entire row 128 and the leading wall stays binary. The worst-case binary deadline at this cutoff is exactly 128. In the usual normalization, the two row-110 branches differ on 16 odd sites (224,611–224,657), with maximum heights 2 and 6. They do not agree by 127; the bad branch still has height 2 there. At 128 they coalesce and are entirely binary. Subsequent rows stay binary.

**Proof.** Weil's exact component verification identifies two possible common row-110 branches and preserves the earlier leading wall. Both branches have representatives on this same primer fixture: the actual tape, and the tape swapping the pair (5,3) to (3,5). The latter is wheel-admissible since the sole changed interior candidate is 3,117,427=1223·2549. Once those branches have been identified from the coarse record no other information enters the tail: absolutely differentiate each of the two seed rows 18 times. Both share left height ≤1 throughout; at depth 127 the genuine alternative is still nonbinary, and at 128 both rows coincide. In the representative replay below the known prime tape computes the two representatives for this identity; it is **not** given to the wheel certifier as an exact measurement.

An independent path enumeration also finds exactly 16 ambiguous row-110 coordinates, all violations of the odd binary lane: 224611, 224613, 224615, 224617, 224619, 224621, 224623, 224625 and 224643, 224645, 224647, 224649, 224651, 224653, 224655, 224657. Thus exact row 110 is genuinely lost if the test at 1223 is omitted, while eventual cooling on the same finite prefix is not.

```js
const N=262144,F=new Uint8Array(3700000),p=[];
for(let n=3;p.length<=N;n+=2)if(!F[n]){p.push(n);for(let j=n*n;j<F.length;j+=2*n)F[j]=1;}
let a=Int16Array.from(p.slice(1),(x,i)=>(x-p[i])/2),b=a.slice();
if(a[224658]!==5||a[224659]!==3)throw Error("fixture");
[b[224658],b[224659]]=[3,5];
const D=a=>a.slice(1).map((x,j)=>Math.abs(x-a[j]));
for(let t=0;t<=128;t++){
  if(Math.max(a[0],b[0])>1)throw Error(["wall",t]);
  if(t===110&&a.filter((x,i)=>x!==b[i]).length!==16)throw Error("seed");
  if(t===127&&!b.some(x=>x>1))throw Error("not sharp");
  if(t===128&&a.some((x,i)=>x!==b[i]||x>1))throw Error("reset");
  if(t<128){a=D(a);b=D(b);}
}
```

This changes only the verifier's finite target and does not give any renewal law for longer prime prefixes.
