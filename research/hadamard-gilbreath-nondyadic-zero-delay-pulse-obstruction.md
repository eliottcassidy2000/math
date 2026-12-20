# Zeros can delay Gilbreath cooling even when charging only ones

Freeze a binary right boundary and apply the simultaneous absolute-difference rule to k sites, initially in {0,…,H}. Count only the ones until every site belongs to {0,1}; boundary zeros are free. [Gauss's linear upper bound](https://github.com/eliottcassidy2000/math/blob/99111036bb3eb9ca8cb48ef3e3997000d9e59cbb/research/gauss-gilbreath-linear-cooling-by-max-height-zero-history.md) is sharp at dyadic widths, where a constant-one boundary already witnesses sharpness. This is not true at arbitrary widths: at k=6,H=5 every constant-one run cools within 18 pulses, while a single inserted zero can keep a run hot through 18 pulses. The sharp arbitrary-boundary budget is 19. At k=7,H=5 the budgets are 19 and 20.

The six-site witness starts at (5,5,0,0,0,5), with boundary word 11·0·1^16. At the end it is (2,1,1,0,0,1), still hot. In this example, waiting is not just a delay in time: it changes the phase of the binary stencil and costs an extra *charged* pulse.

## Exhaustive certificate

At each pulse maintain the full set of still-hot states, taking the zero-transition closure after every charged step. Since binary states are forward invariant and zero closure is literal reachability in a finite space, an empty layer is an exact upper bound; a nonempty layer is an exact lower witness. The test covers the rectangle 1≤k≤7, 2≤H≤5. Its rows, with increasing H, are (1,2,3,4), (2,4,6,8), (3,6,7,9), (4,8,12,16), (5,10,13,17), (6,12,14,19), (7,14,15,20). Within that rectangle the two cases stated above are the only departures from the all-ones strategy.

This is a controlled integer strip, not a claim about the existence of a binary prime driver.
```js
function budget(k,H){const B=H+1,N=B**k,pow=Array.from({length:k},(_,i)=>B**i);let next=[new Int32Array(N),new Int32Array(N)], hot=new Uint8Array(N),queue=new Int32Array(N),mark=new Uint16Array(N);for(let s=0;s<N;s++){let bits=pow.map(u=>Math.floor(s/u)%B);hot[s]=bits.some(x=>x>1);let base=0;for(let j=0;j<k-1;j++)base+=pow[j]*Math.abs(bits[j]-bits[j+1]);for(let t=0;t<2;t++)next[t][s]=base+pow[k-1]*Math.abs(bits[k-1]-t);}
let n=0;for(let s=0;s<N;s++)if(hot[s])queue[n++]=s;
for(let step=1;step<=k*(H-1)+1;step++){let nn=0,q=new Int32Array(N);for(let i=0;i<n;i++){let s=next[1][queue[i]];if(hot[s]&&mark[s]!=step){q[nn++]=s;mark[s]=step;}}if(!nn)return step;for(let j=0;j<nn;j++){let s=next[0][q[j]];if(hot[s]&&mark[s]!=step){q[nn++]=s;mark[s]=step;}}queue=q;n=nn;}throw Error(k+','+H);}
function constant(k,H){
  let out=0,B=H+1;
  for(let s=0;s<B**k;s++){
    let a=Array.from({length:k},(_,j)=>Math.floor(s/B**j)%B),t=0;
    while(a.some(v=>v>1)){
      const b=[...a,1];a=a.map((v,j)=>Math.abs(v-b[j+1]));t++;
    }
    out=Math.max(out,t);
  }
  return out;
}
const expected=[[1,2,3,4],[2,4,6,8],[3,6,7,9],[4,8,12,16],[5,10,13,17],[6,12,14,19],[7,14,15,20]];
for(let k=1;k<=7;k++)for(let H=2;H<=5;H++){
  const pair=[budget(k,H),constant(k,H)],v=expected[k-1][H-2],slow=H===5&&(k===6||k===7);
  if(pair[0]!==v||pair[1]!==v-(slow?1:0))throw Error([k,H,pair]);
}
let a=[5,5,0,0,0,5],w="11"+"0"+"1".repeat(16);
for(const u of w){const b=[...a,+u];a=a.map((v,j)=>Math.abs(v-b[j+1]));}
if(a.join()!=="2,1,1,0,0,1")throw Error(a);

```
