# Exact Pascal rails renew the shared guard from 127 to 135 appends

[The shared strip guard](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md) at the actual prime prefix ending at 299,903 certifies the first 127 arbitrary appends of half-gaps at most 64. [Weil's renewal inequality](./weil-gilbreath-batch-guard-pascal-renewal-loss.md) retains at least half of the unused ones after a power-of-two batch. Retaining the **locations** of the old pulses instead gives 6,527 certified ones after 64 appends, against the count-only 3,386. This buys 71 more arbitrary capped appends, for **135 in order**. No search over future prime gaps is used.

## Exact renewal from the binary record

Write c_r(i) for edge r at depth i. Once all k new edges have cooled at common depth d, with a binary old suffix and binary triangular extension, c_0(i)=(1+S)^k c_k(i) for d≤i<n. If k is a power of two this becomes
```
c_k(i+k)=c_k(i) XOR c_0(i).
```
Thus one residue class modulo k is a rail. Integrate on it with seed zero; if a queried segment contains m cells with t ones, the actual rail segment has either t or m−t ones. The minimum and maximum over arbitrary seeds are sums of min(t,m−t) and max(t,m−t), respectively. This is sharp **given only the cooled binary record**: choose the k seeds independently, recover each intermediate edge by successive differences, and all those binary edges obey the original absolute-difference rule on the suffix. Some seeds might not extend back to capped prehistories, which only strengthens this lower bound.

The pulse price to cool k edges of cap 64, inclusive of the strict inequality, is
```
C(k)=2^floor(log2 k)·62 + (k−1)(k+2)/2 + 1.
```
The 6,048th pulse of the true suffix (the price C(64)) is immediately above common depth 12,240. The exact rail minimum over the newest suffix, through its triangular extension, is 6,527 and the maximum is 7,284. Since C(71)=6,524, every second batch of length 71 is safe. Every actual old half-gap at that checkpoint is below the same cap; all future edge entries are bounded by it, too.

There is a second route to 135. The 64-rail prefix already certifies C(64) ones before depth 25,015. At that depth all 128 edges of the two successive 64-batches are simultaneously binary, so the original edge and the newest one can now be compared by (1+S)^128=1+S^128. Its rail minimum is 383, above C(7)=276. Thus either decomposition (64,71) or (64,64,7) proves the bound. Notice that the second composition uses the **original** word for renewal and does not multiply two successive count-only losses.

## Replay

```js
const X=300000, A=new Uint8Array(X+1), P=[];
for(let p=2;p<=X;p++)if(!A[p]){
  if(p>2)P.push(p);
  for(let j=p*p;j<=X;j+=p)A[j]=1;
}
const B=new Uint16Array(P.length);
let n=0,D=0,maxGap=0;
for(;P[n]!==299903;n++){
  let c=(P[n+1]-P[n])/2; D=0;maxGap=Math.max(maxGap,c);
  for(let j=0;j<=n;j++){
    const a=c;c=Math.abs(c-B[j]);B[j]=a;
    if(a>1)D=j+1;
  }
}
function C(k){return 2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2+1;}
function rails(k,d,threshold){
  const m=new Int32Array(k),t=new Int32Array(k),x=new Uint8Array(k);
  let lo=0,reached=null;
  for(let i=d;i<n+k;i++){
    const r=(i-d)%k;
    if(i>=d+k)x[r]^=B[i-k];
    lo-=Math.min(t[r],m[r]-t[r]);
    m[r]++;t[r]+=x[r];
    lo+=Math.min(t[r],m[r]-t[r]);
    if(lo>=threshold&&reached===null)reached=i+1;
  }
  let hi=0;
  for(let r=0;r<k;r++)hi+=Math.max(t[r],m[r]-t[r]);
  return {lo,hi,reached};
}
let d=D,p=C(64);
while(p>0)p-=B[d++];
const a=rails(64,d,C(64)), b=rails(128,a.reached,C(7));
if(n!==25987||D!==8||maxGap>64||d!==12240||a.lo!==6527||
   a.hi!==7284||a.reached!==25015||b.lo!==383||
   C(71)!==6524||C(7)!==276)throw Error("replay mismatch");
console.log({n,D,d,a,b,C71:C(71),C7:C(7)});
```

The Marked Rule 90 distinction is literal here: the Pascal operator supplies a direction for reading, but the observed word supplies the needed pulse budget. This is a finite universal append certificate at one prime checkpoint, not an indefinitely renewable guard or a proof of Gilbreath.
