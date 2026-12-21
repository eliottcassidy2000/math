# Two raw parity queries certify the unique width-151 edge

On the [sharp million-append certificate](https://github.com/eliottcassidy2000/math/blob/9828de10f4cba8509585559588dd4059efb6f739/research/cauchy-gilbreath-million-right-edges-sharp-146-and-151.md), the edge ending at 11116307 needs prefix mass 126 and its exact shallow drivers supply 124. With the binary horizon supplied, **two XOR queries**, rather than five older individual half-gap parities, suffice and are necessary in the unrestricted parity-completion model. If one reported bit can be wrong, **five fixed reports** are necessary and sufficient, allowing repeated queries. Neither claim lets a synthetic completion masquerade as consecutive primes.

Index raw half-gaps backwards from the right endpoint, starting at zero. The unknown older parity slots are 146 through 150. They give five binary drivers after subtracting the fully known shallow part. The submask transform is triangular with diagonal one, so these five driver bits are independent affine coordinates in the abstract completion model. Their actual values are (0,1,0,0,1). To certify that at least two are one, read just the bits at depths 147 and 150. The uncertain part of the first query is raw parity at slots 146 XOR 147. The uncertain part of the second is slots 146 XOR 148 XOR 150. Known raw parities supply both affine constants. Neither query needs any older magnitude.

## Exact fixed error and erasure budget

More generally let e answers be wrong and let f positions be flagged erasures; set D=2e+f+1. A fixed bank that certifies this particular true completion against all vectors of weight at most one requires exactly ceil(3D/2) reports.

Indeed among the bad completions are zero and the two singletons supported at the actual ones. Their three differences from the actual completion are the two unit support vectors and their XOR. Restrict each query to those two support coordinates. It separates exactly two of the three bad alternatives if nonzero, and zero otherwise. Each alternative must be separated in at least D positions: with fewer, the two error/erasure transcript balls intersect. Thus 2n≥3D. Conversely read the two support bits and their XOR with multiplicities floor(D/2), ceil(D/2), ceil(D/2), in any order among types. Each bad completion has support bits 00, 10, or 01 while the actual word is 11. All three separations cost at least D, so nearest-consistent certification is exact even though other good completions need not be certified.

This is a certificate for one observed edge, with known shallow magnitudes and a supplied binary horizon. It neither proves the binary horizon from scratch nor treats the five parity completions as prime-adjacency data. The general mechanism is a marked support restriction, with the Walsh rows providing fault redundancy rather than more raw magnitudes.

```js
const N=11116307,s=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=N;p.length<152;i--)if(!s[i])p.push(i);
const raw=p.slice(0,151).map((v,i)=>(v-p[i+1])/2);
let row=raw.slice(),d=[];
while(row.length){d.push(row[0]);row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));}
let m=0,need=0;
for(let i=0;i<146;i++){if(d[i]>1)need=Math.max(need,m+2*d[i]-1);m+=d[i];}
if(m!==124||need!==126||d.slice(146).join()!=="0,1,0,0,1")throw Error("edge");
for(const [i,expected] of [[147,"147,146"],[150,"150,148,146"]]){
 let z=0,terms=[];
 for(let j=i;;j=(j-1)&i){z^=raw[j]&1;if(j>=146)terms.push(j);if(!j)break;}
 if(z!==1||terms.join()!==expected)throw Error("query");
}
```
