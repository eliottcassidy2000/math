# Exact six nonzero omissions with one erasure at 68,359 errors

Neményi's [named two-cycle XOR obstruction](https://github.com/eliottcassidy2000/math/blob/67d19f8f90cb7bc2cd3367bdaacc2a618152d0bb/research/fermat_phase_lag14_capacity_two_endpoint_ladder_20261214.md) proves that seven nonzero slots cannot be omitted. The following six-slot witness attains that bound:
`175224, 117618, 166862, 54417, 65077, 77129`.
The free slot 0 can also be omitted. All twelve retained slots stay. The resulting distance is exactly 136720 across all 64 local phases, hence it supports 68359 wrong replies and one permanent erasure. The critical pairs also cross quotient blocks, so the same minimum applies to quotient-only recovery. Both require exactly **274158 added slots** at 274177 alone. This argument makes no claim for the mixed-prime bank or for the capacity-three gap in [the no-erasure model](https://github.com/eliottcassidy2000/math/blob/5c4959de63da2c544e25e5457609c1dd57aca2e8/research/fermat_phase_one_below_physical_error_ceiling_20261214.md).

Capacity-two proof in brief: six or fewer nonzero omissions is necessary by Neményi's result. At seven omissions the 18 lower bound on every nonzero cut and the 128 total budget leave only seven weight-18 cuts or six weight-18 cuts and one weight-20 cut. The former is impossible from the (12,6)/(6,12) split, and the latter is excluded by the checked named XOR on the two saturated parity cycles. For the upper bound, the following independent replay compares *every* pair distance before and after the displayed omissions.

```js
const p=274177,R=new Uint8Array(p);for(let i=0;i<p;i++)R[i*i%p]=1;
function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
const rows=Array.from({length:64},(_,i)=>{let n=i+8,a=pow(2,pow(2,n-1,128),p),c=pow(2,2*n+3,p),f=(a*a+1)%p;const r=new Uint8Array(p);for(let j=0,x=(a+1)%p;j<p;j++,x=(x+c)%p)r[j]=R[(x*x%p-f+p)%p];return r;});
const B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
const omit=[0,175224,117618,166862,54417,65077,77129], pairs=[];
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const packed=rows.map(r=>{const b=new Uint32Array(Math.ceil(p/32));for(let j=0;j<p;j++)b[j>>5]|=r[j]<<(j%32);return b;});
let min=p, gap=p, omittedMin=p;
for(let j=1;j<64;j++)for(let i=0;i<j;i++){
 let d=0;for(let k=0;k<packed[i].length;k++)d+=pop(packed[i][k]^packed[j][k]);
 if(j-i===14||j-i===50){if(d!==136722||(i>>2)===(j>>2))throw Error("cycle");pairs.push([i,j]);}
 else gap=Math.min(gap,d);
 omittedMin=Math.min(omittedMin,d-omit.reduce((s,k)=>s+(rows[i][k]^rows[j][k]),0));
 min=Math.min(min,d);
}
let least=p,z=[];
for(let j=0;j<p;j++){let n=0;for(let [a,b] of pairs)n+=rows[a][j]^rows[b][j];if(n)least=Math.min(least,n);else z.push(j);}
if(min!==136722||gap!==136758||pairs.length!==64||least!==18||z.join()!=="0"||omittedMin!==136720||omit.some(j=>B.includes(j)))throw Error("certificate");
console.log({omittedMin,least,omitted:omit.length,added:p-B.length-omit.length});
```
