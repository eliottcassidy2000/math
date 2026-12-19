# Exact width-three cooling takes the prime-2 guard from 248 to 249 appends

At the true prefix ending at 299,903, *every* sequence of **249** new half-gaps in [0,64] yields all 249 apices binary in order. This uses the same original-word parity renewal model as [the 248 certificate](./cauchy-gilbreath-multistage-original-word-optimal-depth-248.md), but sharpens its integer cooling budget instead of searching more schedules with the old budget.

The [general pulse charge](https://github.com/eliottcassidy2000/abstract-structures/blob/2aaae66ef8a57528f0f3f0bd5570e21f69af5a27/abstract-concepts/gilbreath-arbitrary-sparse-binary-tail-pulse-budget.md) certifies widths 1,2,3 with 63,127,130 ones at cap 64. The exact thresholds are **63,126,127**. The width-three improvement is used near the end of the new schedule: **7,7,7, fourteen batches of 15, then 3,15**. Just before the three-batch the count is 231 and the common depth is 23,952; at count 234 it is 24,460; the last batch cools by depth 26,205 within the edge after 234 appends. The binary triangular corner then gives its remaining apices.

## Exact integer thresholds

Initialize the reachable set to all hot vectors in {0,…,64}^d. For each additional required pulse, apply the boundary-1 transition and then take its finite closure under the boundary-0 transition, dropping cold states. This covers every binary driver, including unbounded gaps between ones: before the first one, the initial set already includes every hot state; after any one, all possible zero runs (including zero zeros) are traversed. Cold states are absorbing in the Boolean cube, so pruning them cannot hide a hot later state. The least number of ones for which the set is empty is the exact universal threshold. The state graph and checks require no knowledge of the incoming suffix orientation beyond the transition x_j←|x_j−x_(j−1)| using simultaneous old heights.

```javascript
function exactCharge(H,d){
  const b=H+1,N=b**d,z=new Int32Array(N),o=new Int32Array(N),hot=new Uint8Array(N);
  for(let p=0;p<N;p++){
    let s=p,x=s%b,z0=x,o0=Math.abs(x-1),m=b;
    if(x>=2)hot[p]=1;s=(s-x)/b;
    for(let j=1;j<d;j++){
      const y=s%b;if(y>=2)hot[p]=1;
      z0+=m*Math.abs(y-x);o0+=m*Math.abs(y-x);
      m*=b;s=(s-y)/b;x=y;
    }
    z[p]=z0;o[p]=o0;
  }
  let q=new Int32Array(N),n=0;
  for(let p=0;p<N;p++)if(hot[p])q[n++]=p;
  let count=0;
  while(n){
    const nex=new Int32Array(N),seen=new Uint8Array(N);let k=0;
    for(let j=0;j<n;j++){
      let x=o[q[j]];
      while(hot[x]&&!seen[x]){seen[x]=1;nex[k++]=x;x=z[x];}
    }
    q=nex;n=k;count++;
  }
  return count;
}
const small=[0,1,2,3].map(d=>d?exactCharge(64,d):0);
if(String(small)!=="0,63,126,127")throw Error(String(small));
// Substitute this C into the original-word replay:
const C=k=>k<=3?small[k]:2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2+1;
```

With this replacement, the [248 replay](./cauchy-gilbreath-multistage-original-word-optimal-depth-248.md) prints best=249 and terminal depth 26,205; replace its final assertion accordingly. No claim is made that these three are the only widths where the general cooling rule can be sharpened, or that the conditional future cap holds indefinitely for actual primes.
