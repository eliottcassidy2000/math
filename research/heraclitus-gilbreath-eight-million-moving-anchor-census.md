# Millions of moving anchors for the sharp row-174 mixed-fault comparison

[Euler's two interval bits](https://github.com/eliottcassidy2000/math/blob/1f3ef71e153647e20ebe9a01cb79a8b83ffb5f88/research/euler-eight-million-two-interval-bits-sharp-row174.md) certify the original seven-test, 8,388,608-gap row-174 fixture. The two hot cuts 5417988 and 6957867 can each move by −4 in prime-position units. The [sharp feedback laws](https://github.com/eliottcassidy2000/math/blob/6e90a080b5c80b8184a0c7829a6efdb92ed7cc2f/research/heraclitus-gilbreath-row174-exact-vs-bit-all-mixed-faults.md) require enough fresh partners per mark; an independent team proof gave the same formulas. Here is a whole-fixture anchor census and a larger rigorously certified noise range, with no new prime tests or magnitude reads.

At an anchor rank with forward candidate positions X, take U=X−p where p is the reference position. Subtract the reference interval subtotal, with orientation chosen consistently. For either target cut the sets of possible deviations, in prime-position units, are U and U+4 up to negation. Thus **no two positions in X differing by exactly 4** is the sufficient and necessary condition for a one-bit membership function to decode the mark irrespective of which anchor state occurs. This asserts necessity in the model treating all members of X as available under either mark value, not necessity in the correlated full tape. The test reports set membership, not the exact subtotal; the unique cross interval can still report its full value in the exact-sum strategy. Use the same partner at both marks if desired: the physical intervals are distinct.

Forward scan over all ranks, omitting the two marks:

| Partner census | Eligible ranks |
|---|---:|
| Exact singleton positions | 6,052,464 |
| All positions share the modulo-3 residue | 6,114,618 |
| All positions share the modulo-8 residue (modulo 4 in half-gap units) | 6,236,323 |
| No two positions differ by 4 | **6,300,868** |

So the preceding sharp laws hold at least whenever 2t+e+1≤**6,300,868**, not merely within the initial 3191-anchor calibration. For example, the exact-versus-bit gap without erasures is certified through 3,150,433 wrong replies. The one-bit membership criterion contributes 248,404 partners beyond exact singleton anchors, and 64,545 beyond the modulo-4 half-gap test. It compares two sets of possible readings, not just whether an anchor itself is uniquely known. This scans the whole final supplied coarse tape; it does not authorize using future partner ranks at a smaller online prefix.

## Exact replay

Use the [standard coarse band convention](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md). A streaming sieve only emits the next reference prime, whose gap creates the band. The anchor graph subsequently filters **all** band candidates; the reference position labels comparisons but does not prune states. Only the current forward rank is stored. States are ordered, share one residue mod 4, and so any forbidden separation 4 occurs between adjacent states.

```js
const N=8388608,S=new Uint8Array(149000000),Q=[3,5,7,11,13,61,151];
const marks=new Set([5417988,6957867]);S[0]=S[1]=1;
for(let p=2;p*p<S.length;p++)if(!S[p])for(let a=p*p;a<S.length;a+=p)S[a]=1;
const test=u=>Q.every(q=>u===q||u%q);
let X=[3],Y=[],z=3,f=1,a3=1,a8=1,g=1,peak=1,seen=[];
for(let i=1;i<=N;i++){
 let p=z+2;while(S[p])p+=2;if(p>=S.length)throw Error("sieve");
 const b=(p-z)/2,l=b<3?b:3+4*Math.floor((b-3)/4)+((b-3)&1),h=l<3?l:l+2;Y.length=0;
 for(const k of X){const a=k+2*l,b=k+2*h;if(Y.at(-1)!==a&&test(a))Y.push(a);if(b!==a&&test(b))Y.push(b);}
 [X,Y]=[Y,X];if(!X.length)throw Error(i);z=p;peak=Math.max(peak,X.length);
 if(marks.has(i)){seen.push(X.join());continue;}
 if(X.length===1)f++;
 if(X.every(x=>(x-p)%3===0))a3++;
 if(X.every(x=>(x-p)%8===0))a8++;
 if(X.every((x,k)=>!k||x-X[k-1]!==4))g++;
}
if([f,a3,a8,g,peak,z].join()!=="6052464,6114618,6236323,6300868,5,148948157"||
   seen.join(";")!=="93685639,93685643;122164663,122164667")throw Error("census");
```

The count does not assume primes are random or that new prime prefixes stay below depth 174.
