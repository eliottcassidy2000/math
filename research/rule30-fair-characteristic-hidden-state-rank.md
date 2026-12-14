# A fair Rule 30 characteristic needs at least 54 hidden states

**Finite rank certificate, not exclusion of all finite HMMs.** In the right-moving speed-one model of [the geometric-run/non-Markov theorem](https://github.com/eliottcassidy2000/math/commit/dc0e2b01904771095b857b2247d4b089df07f6f2), the joint probability matrix of six past and six future **flip bits** has a nonzero 48×48 minor. For six trace bits and seven following trace bits the matrix has a nonzero 54×54 minor. Consequently even an HMM with distinct transition or emission laws at each tick would need at least 48 or 54 states at the cut, respectively. The proof only uses conditional independence of the past and future given the state at the cut. It does not borrow the infinite-state conclusion from the different [cap-two Gilbreath clock](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8), and is not about the single-seed center.

For twelve flips, enumerate the 24 initial bits strictly to the right of the marked bit. In a word whose first bit is the low bit, one step of the right-moving map is x XOR ((x>>1) OR (x>>2)); the flip is the OR of its lowest two bits. Every trace word is equivalent to the first trace bit together with its consecutive XOR word. That first trace bit is fair and independent of the entire flip word. Thus both matrices are integral count matrices divided by a common scalar, and rank modulo a prime is a valid rational rank lower bound.

Exact independent replay (modulus 1000003, a prime; the second returned value is the product of nonzero pivots):
```js
const p=1000003,n=12;
const c=new Uint32Array(1<<n);
for(let raw=0;raw<1<<(2*n);raw++){
 let x=raw,w=0;
 for(let j=0;j<n;j++){w=2*w+Number((x&3)!==0);x^=(x>>>1)|(x>>>2)}
 c[w]++;
}
function power(x,n){let y=1;while(n){if(n&1)y=y*x%p;x=x*x%p;n>>=1}return y}
function rank(h,w,count){
 let a=Array.from({length:h},(_,i)=>Array.from({length:w},(_,j)=>count(i*w+j)%p));
 let r=0,v=1;
 for(let j=0;j<w;j++){
   let i=r;while(i<h&&!a[i][j])i++;
   if(i===h)continue;
   [a[i],a[r]]=[a[r],a[i]];
   v=v*a[r][j]%p;const f=power(a[r][j],p-2);
   for(let u=r+1;u<h;u++){
     const s=a[u][j]*f%p;
     for(let k=j;k<w;k++)a[u][k]=(a[u][k]-s*a[r][k]%p+p)%p;
   }
   if(++r===h)break;
 }
 return [r,v];
}
function dif13(b){
 let x=0;for(let i=11;i>=0;i--)x=2*x+(((b>>i)^(b>>(i+1)))&1);
 return x;
}
const flips=rank(64,64,i=>c[i]);
const trace=rank(64,128,i=>c[dif13(i)]);
if(flips.join()!= "48,772625" || trace.join()!= "54,794568")throw Error("rank");
```
The full matrix ranks over Q could be higher; the certificate does not claim these bounds are optimal. The counts are independent of the recurrent-orbit forecast calculation after a long zero run.
