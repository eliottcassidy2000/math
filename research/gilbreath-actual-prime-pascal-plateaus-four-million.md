# Actual-prime Pascal plateaus on 2^22 half-gaps

This measures the deterministic part of [Hadamard's fixed-parity series test](https://github.com/eliottcassidy2000/math/blob/7aece1971a0c3f58ab03fff506435a2214bd450d/research/gilbreath-cap-three-fixed-parity-random-marks-exact-series-criterion.md) and [Euler's plateau-density threshold](https://github.com/eliottcassidy2000/math/blob/a8d6a0db2aa6aa48347c088565418ccfae5ddfc3/research/gilbreath-fixed-parity-exact-threshold-and-clustered-dependence.md), on the same endpoint as [Gauss's actual-height run](https://github.com/eliottcassidy2000/math/blob/1e3be3026ed599767c38558c6cf4adbc8b04086d/research/gilbreath-cap-four-reset-flip-and-extreme-extinction.md). This replay uses only parity and does not copy the finite actual height certificate.

Start at prime 3, omit the special initial gap 2→3, and take 4,194,304 successive odd-prime half-gaps ending at 71,378,621. The Pascal transform w has **2,096,795 ones**. Its longest zero plateau is **24**, unique, at zero-based indices 1,451,839 through 1,451,862 inclusive. Therefore the first-even depth k_N on each of these prefixes differs from the prefix length N by at most 24. This statement is finite; in particular it does not estimate the limsup over *all* prefixes.

| Number of gaps | Maximal zero run so far | Ones |
| ---: | ---: | ---: |
| 65536 | 15 | 32870 |
| 131072 | 17 | 65782 |
| 262144 | 17 | 131207 |
| 524288 | 17 | 262396 |
| 1048576 | 21 | 523982 |
| 2097152 | 24 | 1048791 |
| 4194304 | 24 | 2096795 |

This data can be used directly in the [exact cap-three full-wall edit test](gilbreath-cap-three-full-wall-minimum-parity-preserving-edits.md): if a fixed parity tape were realized in cap three, its required interval I_j begins in [0,24] throughout this finite range. Indeed I_j starts at j−b(j), exactly the trailing zero-run length of the Pascal wall tape. Once any inner mark with index at least 24 has been included, every later tested interval in this range contains it. The finite measurement neither assumes the actual half-gaps are cap three nor establishes a globally safe wall.

## Replay

The loop is the binary subset zeta transform: the i-th row adds exactly indices j whose binary digits are a subset of i, which are precisely the odd binomial coefficients by Lucas parity.

```js
function parityData(R=22, xmax=72000000){
const n=1<<R, bad=new Uint8Array((xmax>>1)+1), input=new Uint8Array(n);
for(let p=3;p*p<=xmax;p+=2)if(!bad[p>>1])for(let j=p*p;j<=xmax;j+=2*p)bad[j>>1]=1;
let last=3,k=0;
for(let p=5;p<=xmax&&k<n;p+=2)if(!bad[p>>1]){input[k++]=((p-last)>>1)&1;last=p;}
if(k!==n)throw Error("short supply");
const w=input.slice();
for(let j=1;j<n;j+=j)for(let i=0;i<n;i+=j+j)for(let l=0;l<j;l++)w[i+j+l]^=w[i+l];
let prev=-1,gap=0,max=[-1,0],ones=0,top=[], hist=[], r=[];
const theta=[.5,.9,.99,.999], mass=theta.map(()=>0);
for(let i=0;i<n;i++){
 if(w[i]){gap=0;prev=i;ones++;}else{gap++;if(gap>max[1])max=[i,gap];}
 hist[gap]=(hist[gap]||0)+1;
 theta.forEach((a,j)=>mass[j]+=a**(prev+1));
 if(((i+1)&i)===0)r.push({N:i+1,lastOne:prev,maxRun:max.slice(),ones,mass:mass.slice()});
}
return {max,last,n,r,hist};
}
const x=parityData();
if(x.last!==71378621||x.n!==4194304||x.max.join()!=="1451862,24"||x.hist[24]!==1||x.hist[0]!==2096795)throw Error("plateaus");
```
