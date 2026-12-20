# The seven inherited tests fail at row 174 on the eight-million fixture

[The actual eight-million tape](https://github.com/eliottcassidy2000/math/blob/9bef9ff49c312fbaa488237aedb1c9789fa2ebf4/research/euclid-gilbreath-eight-million-actual-sharp-row174.md) first becomes binary at row 174. The linked wheel {3,5,7,11,13,61,151} that worked at the previous doubling does **not** certify this row, even with the endpoint supplied.

At zero-based raw indices 5,417,987 and 5,417,988, replace the half-gaps (5,3) by (3,5). Both preserve their usual bands and parities. The single shifted candidate prime position is

    93,685,643 -> 93,685,639 = 5,897 × 15,887.

The endpoint is unchanged. The two factors are prime and neither belongs to the inherited wheel. In row 174, starting at zero-based cell 5,417,978, the genuine seven entries (1,0,0,1,0,0,0) become (5,0,6,1,8,0,8). The edit survives any extension of the tape past its backward cones.

Consequently **every** wheel certifying this specific depth-174 output must test at least one of 5,897 or 15,887. No ceiling below 5,897 works, even if every smaller prime is tested. This does not assert that adjoining 5,897 suffices, or any unconditional minimum panel size at the new depth: earlier lower witnesses were built for row 161 and must be retested here before reusing them.

Independent direct-cone verification:
```js
const N=5418150,limit=93700000,S=new Uint8Array((limit>>1)+1),p=new Int32Array(N+32);
let k=0;
for(let q=3;k<p.length&&q<limit;q+=2)if(!S[q>>1]){
 p[k++]=q;if(q*q<limit)for(let j=q*q;j<limit;j+=2*q)S[j>>1]=1;
}
const a=5417987,b=5417988,c=5417978,d=174;
const g=i=>(p[i+1]-p[i])/2;
if(g(a)!==5||g(b)!==3||p[b]!==93685643||p[N]!==93688457)throw Error("raw fixture");
const fold=x=>{for(let n=x.length;n>1;n--)for(let i=0;i+1<n;i++)x[i]=Math.abs(x[i]-x[i+1]);return x[0];};
const trueRow=[], falseRow=[];
for(let j=c;j<c+7;j++){
 const x=Array.from({length:d+1},(_,i)=>g(j+i)), z=x.slice();z[a-j]-=2;z[b-j]+=2;
 trueRow.push(fold(x));falseRow.push(fold(z));
}
function prime(q){for(let d=2;d*d<=q;d++)if(q%d===0)return false;return true;}
if(!prime(5897)||!prime(15887)||5897*15887!==p[b]-4||String(trueRow)!=="1,0,0,1,0,0,0"||
   String(falseRow)!=="5,0,6,1,8,0,8")throw Error("witness");
```
The witness was found by sweeping 559 wheel-admitted endpoint-balanced two-edit excursions with span at most 18 in a window of 5,001 possible starts around the new actual deadline jump. The verification above requires no claim of completeness of that sweep.
