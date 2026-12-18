# One actual prime window cools on both parities through depth 1,532,771

Start at the odd prime 4,640,443 and use consecutive primes through 29,999,999. As in the [even-lane certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/c4036a2763011cd4ba5800364adef8577436c491/abstract-concepts/gilbreath-depth122-actual-binary-lane-runway.md), start the difference triangle with half-gaps. The original even-lane argument reaches depth 646,490 without making a statement about the late odd depths.

**Both-parity certificate.** From depth 122 through 1,532,771, every leading entry is 0 or 1 except at depth 123, where it is 2. At the final depth it is 1. This is a finite statement for this prime window, not for all prime windows and not for the sequence starting at 2.

The depth-122 row of this window has 1,532,650 entries. Advance it by 39 exact integer differences. All 1,532,611 entries in the depth-161 row are binary. Depth 160 still has a 2 somewhere in its row, even though its leading entry is binary. Integer absolute difference is XOR on binary input; hence the entire remaining finite triangle from depth 161 is binary, with no parity qualification. The replay explicitly checks the leading entries at depths 122 through 160 rather than presuming they cool. Restricting to the earlier ending prime of the even-lane certificate, the entire shorter row already becomes binary at depth 146.

For the exact apex values rather than merely the height bound, compute a subset XOR transform of the depth-161 row. The binomial coefficients mod 2 are 1 precisely on the submasks of the horizon index, from the factorization of (1+x)^r in F₂. This gives the leading value on each of the 1,532,611 later depths in O(L log L) reads: 765,400 ones and 767,211 zeros. The entries at depths 646,490 and 1,532,771 are both 1. The proof uses a fully binary **integer** row, so the transform is not being used to infer that a positive even height is zero.

## Replay

The streaming sieve and depth-122 construction follow the linked witness source. This checks the full identified suffix, exact integer transients, and the entire binary apex word.
```js
const cap=30000000,C=new Uint8Array((cap>>1)+1),D=new Int32Array(123),A=[],P=[];
for(let p=3;p*p<=cap;p+=2)if(!C[p>>1])for(let i=p*p;i<=cap;i+=2*p)C[i>>1]=1;
let last=0,n=0;
for(let p=3;p<=cap;p+=2)if(!C[p>>1]){if(last){let v=(p-last)/2;for(let i=0,j=Math.min(123,n);i<j;i++){let w=D[i];D[i]=v;v=Math.abs(v-w);}}if(n>=123){A.push(D[122]);P.push(p);}last=p;n++;}

const j0=P.indexOf(4642493),v=Int32Array.from(A.slice(j0)), W=646369;
let size=v.length,hot=[],base=null,at=null,prebit;
const total=size;
for(let t=0;t<=39;t++){
 let peak=0;for(let i=0;i<size;i++)peak=Math.max(peak,v[i]);
 if(v[0]>1)hot.push([122+t,v[0]]);
 if(t>=24&&base===null&&v.subarray(0,W-t).every(x=>x<=1))base=122+t;
 if(peak<=1){at=122+t;break;}
 prebit=peak;
 for(let i=0;i<size-1;i++)v[i]=Math.abs(v[i]-v[i+1]);size--;
}
const B=Uint8Array.from(v.subarray(0,size));
for(let step=1;step<B.length;step*=2)for(let r=step;r<B.length;r++)if(r&step)B[r]^=B[r-step];
const counts=B.reduce((s,x)=>s+x,0);
if(total!==1532650||at!==161||prebit!==2||base!==146||JSON.stringify(hot)!=="[[123,2]]")throw Error("runway");
const out={total,at,base,prebit,hot,counts,zeros:size-counts,startEndpoint:P[j0],lastEndpoint:P.at(-1),lastDepth:at+size-1,last:B.at(-1),at646490:B[646490-at]};
if(counts!==765400||size-counts!==767211||out.lastDepth!==1532771||out.last!==1||out.at646490!==1)throw Error("binary apex word");
console.log(out);

```
