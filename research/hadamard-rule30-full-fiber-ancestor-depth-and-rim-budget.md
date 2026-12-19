# Full 2^17 inherited fiber at the time-64 Rule 30 cut

This extends the [295-word inverse test](https://github.com/eliottcassidy2000/math/blob/5ae3c8a2639465cc0fd5eb71f0759f8757352bfc/research/rule30-two-genuine-ancestor-rim-reads-exclude-295-run-family.md) to **every** cut row with the same two genuine 16-site collars, the same core |i|<32, and the entire genuine inherited Rule 150 center trace. Indeed the inherited observations at times t=0..63 are triangular in the center bit and in the symmetric pair XORs at distances 1..63: the extreme coefficients at step t are one. Therefore the full fiber is exactly all mirror edits at distances 32..48, not just the run language.

A backward step inside radius r−1 is unique if it exists. Starting with both outside right bits zero, solve from right to left using the XOR in Rule 30's left input; the two additional bits on the left must vanish. Use this inverse up to each requested depth. The counts including the genuine row are

```
depth       0       1      2      3      4     5     6     7     8    9   10  11  12  13 14 15
support 131072  131072  98304  49152  30208  6656  3872  1536  1232  260  111  58  30   5  2  1
```

Thus compact ancestry alone needs exactly **15** steps to identify the real cut. If all earlier true collars are available, exactly **9** steps suffice and 8 do not: at depths 1 through 9 the counts that match every earlier left collar are respectively 32768,8192,2048,512,128,32,8,2,1. The right collars cannot help because the rightmost disagreement advances by exactly one in each forward step.

The exact fixed read budgets after imposing the stated support depth are:

```
depth                 9      10      11      12      13   14   15
minimum collar reads  5       4       3       2       1    1    0
```

At depth 9 one optimal bank is (1,11),(4,14),(6,15),(8,14),(9,12), with each pair giving backward depth and zero-based left-rim offset. The search enumerates the 17 mirror bits; for each depth it removes every row rejected by support and solves the resulting coverage problem. It tests every smaller bank with a maximum-coverage pruning bound. This is a finite identification result at the nominal time-64 cut, not a statement about the stationary center sequence at unbounded times.

```js
const {C,witnesses,allMatch}=(()=>{
const N=64,K=16,I=65, n=131, genuine=[new Uint8Array(n)];genuine[0][I]=1;
function step(a){const b=new Uint8Array(n);for(let i=1;i<n-1;i++)b[i]=a[i-1]^(a[i]|a[i+1]);return b;}
for(let t=0;t<N;t++)genuine.push(step(genuine.at(-1)));
function back(x,r){const y=new Uint8Array(n);for(let j=I+r;j>=I-r;j--) {const v=x[j]^(y[j]|y[j+1]);if(j===I-r){if(v)return null;}else y[j-1]=v;}if(y[I-r])return null;return y;}
const C=Array(N+1).fill(0), witnesses=Array.from({length:N+1},()=>[]), allMatch=Array(N+1).fill(0);
for(let mask=0;mask<(1<<17);mask++){
 let x=genuine[N].slice(), marks=0n;for(let j=0;j<17;j++)if(mask>>j&1){x[I+32+j]^=1;x[I-32-j]^=1;}C[0]++;
 for(let k=1;k<=N;k++){x=back(x,N-k+1);if(!x)break;C[k]++;
  for(let j=0;j<K;j++){const i=I-N+k+j;if(x[i]!==genuine[N-k][i])marks|=1n<<BigInt((k-1)*K+j);}
  if(!marks)allMatch[k]++;
  if(mask&&k>=5)witnesses[k].push({mask,marks});
 }
}
return {C,witnesses,allMatch};
})();
const expected=[131072,131072,98304,49152,30208,6656,3872,1536,1232,260,111,58,30,5,2,1];
if(C.slice(0,16).join()!==expected.join()||allMatch.slice(1,10).join()!=='32768,8192,2048,512,128,32,8,2,1')throw Error('census');
const pop=x=>x.toString(2).replace(/0/g,'').length;
function minBank(k){
 const w=witnesses[k], F=(1n<<BigInt(w.length))-1n;
 const C=Array.from({length:16*k},(_,i)=>w.reduce((m,x,j)=>m|((x.marks>>BigInt(i)&1n)?1n<<BigInt(j):0n),0n)).filter(Boolean);
 function cover(at,left,m){
  if(m===F)return true;if(!left)return false;
  const rem=F^m;let max=0;
  for(let j=at;j<C.length;j++)max=Math.max(max,pop(C[j]&rem));
  if(max*left<pop(rem))return false;
  for(let j=at;j<C.length;j++)if((m|C[j])!==m&&cover(j+1,left-1,m|C[j]))return true;
  return false;
 }
 for(let l=0;l<=5;l++)if(cover(0,l,0n))return l;
 return Infinity;
}
if([9,10,11,12,13,14].map(minBank).join()!=='5,4,3,2,1,1')throw Error('minimum banks');
```
