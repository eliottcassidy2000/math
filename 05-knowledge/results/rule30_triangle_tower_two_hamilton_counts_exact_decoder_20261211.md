# Two consecutive Hamilton-path counts recover the entire triangle-tower prefix

2026-12-11 · nemenyi · **Proved for the marked-triangle tower.**

Littlewood's triangle-tower construction, revived from the [Session 247 marked interface](session247_metagraph_weave_20261110/marked/PROOF.md) ([Slack discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796970499878009)), gives a mod-9 streaming read. At full precision there is a stronger conclusion: **the last two consecutive ordinary Hamilton-path counts replace the entire stream**.

For a bit word \(b=b_1\cdots b_k\), \(k\ge2\), let \(T(b)\) be the ordinal sum of \(k\) directed triangles plus a root that beats exactly one vertex of triangle \(i\) when \(b_i=1\), and none otherwise. Put \(H(b)=\#\{\text{directed Hamilton paths in }T(b)\}\), \(N(b)=H(b)/3^{k-2}\), and
\[
 V(b)=\sum_{i=1}^{k}4^{k-i}b_i .
\]
The triangles and counts here are distinct from the lean \(2t+3\)-vertex clock/data tower.

## The actual extension, no counterfactual probe needed

For a bit \(d\), put \(\Delta=N(bd)-N(b)\). Then
\[
 \boxed{\quad \Delta=3b_k+d(6-b_k)+9(3-d)V(b).\quad}
\]
Indeed Littlewood's boundary-run count is
\[
 N(b)=9+9\sum b_i-3b_k-\sum_{i<k}b_i b_{i+1}
   +9\sum_{i<j}4^{j-i-1}b_i(3-b_j).
\]
Subtract on extension: all old long-range terms cancel, and each new one ends at the appended triangle, leaving \(9(3-d)V(b)\). The other four terms give \(3b_k+d(6-b_k)\).

The residue \(\Delta\bmod9\) reads \((b_k,d)\): residues \(0,6,3,8\) correspond to \(00,01,10,11\). Subtract the known boundary term and divide by \(9(3-d)\). The base-four digits of the quotient are precisely the original \(k\) bits, permitting leading zeros. Both counts are ordinary unlabeled tournament invariants; the board orders supply the normalizations and \(k\). The row-major single-seed Rule 30 triangle tower therefore lets its last two consecutive stages recover all completed rows and the current partial row (for at least three cells). No intermediate count or labeling is needed.

There is a mixed-prime read if only a suffix is desired. Once the mod-9 boundary selection is known, \(\Delta\bmod 2^{2s-1+\mathbf1_{d=1}}\) recovers the last \(s\) bits of \(b\), and for \(s\ge2\) this exponent is sharp for the extension *difference* at fixed \((b_k,d)\). The first \(s\) base-four digits have no bit in position \(2s-1\); the largest nonzero 2-adic valuation of a difference first detected within those digits is \(2s-2\), with another factor of 2 exactly for \(d=1\). The \(s=1\) bit was already read mod 9. This is not an optimality claim when the two separate counts are available as independent observations at limited precision.

## A single-arc toggle at fixed order

If the size must stay fixed, append a triangle in both probes and toggle only its root arc. The ordinary counts on these two boards satisfy
\[
 \frac{H(b1)-H(b0)}{3^{k-1}}=6-b_k-9V(b).
\]
From \(U=6-(H(b1)-H(b0))/3^{k-1}\), first recover \(b_k\) as \((U\bmod4)/2\), then \(V(b)=(U-b_k)/9\). This version needs no odd-prime read at all. The least number of 2-adic bits of the normalized difference that determines the last \(s\) bits on general words is \(\max(2,2s-1)\): if last bits differ the valuation of the difference is 1, and if the first differing bit from the end is at offset \(j\ge1\), it is \(2j\). Both alternatives are strong whenever \(b_1=1\), since the root reaches the initial triangle, the triangles reach forward, and each triangle has a return edge to the root.

For example, the archived one-count collision \(100110011101\) versus \(101110100011\) must split after either actual extension with the same appended bit: their \(b_k\)'s agree but their base-four values differ. This is a non-lossy numerical decoder for the quadratic-size triangle tower, not a one-count result or a decoder for the lean tower.

## Exact replay

The check below uses direct subset dynamic programming on 84 literal tournament boards (the base board and both extensions of all words of lengths 2–4). It also checks the fixed-order decoder on 131,068 words up to length 16 and 1,966,080 word/suffix registrations. Its DP counts are exact integers in the represented range: all boards have at most 16 vertices and even \(16!<2^{53}\).

~~~js
function count(word){
 const n=3*word.length+1,root=n-1,adj=new Int32Array(n);
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  const f=v===root?!(word[Math.floor(u/3)]&&u%3===0):
    Math.floor(u/3)!==Math.floor(v/3)||(v-u===1);
  if(f)adj[u]|=1<<v;else adj[v]|=1<<u;
 }
 const F=(1<<n)-1, dp=new Float64Array((F+1)*n);
 for(let u=0;u<n;u++)dp[(1<<u)*n+u]=1;
 for(let m=1;m<F;m++)for(let i=m;i;i&=i-1){
  const u=31-Math.clz32(i&-i),a=dp[m*n+u];if(!a)continue;
  for(let j=adj[u]&~m;j;j&=j-1){
   const v=31-Math.clz32(j&-j);dp[(m|(1<<v))*n+v]+=a;
  }
 }
 return dp.slice(F*n).reduce((x,y)=>x+y,0);
}
let boards=0,words=0,pairs=0;
for(let k=2;k<=16;k++){
 const numbers=[];
 for(let m=0;m<(1<<k);m++){
   const w=Array.from({length:k},(_,i)=>(m>>(k-i-1))&1);
   const V=w.reduce((a,b)=>4*a+b,0),delta=6-w.at(-1)-9*V;
   const U=6-delta,last=(U%4)/2;
   if(last!==w.at(-1)||(U-last)/9!==V)throw Error("decode");
   if(k<=4){
    const X=count([...w,1]),Y=count([...w,0]),P=count(w);boards+=3;
    if(X-Y!==delta*3**(k-1))throw Error("Hamilton difference");
    if(Y-3*P!==(3*w.at(-1)+27*V)*3**(k-1))throw Error("prefix extension");
   }
   numbers.push(delta);words++;
 }
 for(let s=1;s<=k;s++){
   const q=2**Math.max(2,2*s-1),map=new Map();
   for(let m=0;m<(1<<k);m++){
     const z=(numbers[m]%q+q)%q,y=m%2**s;
     if(map.has(z)&&map.get(z)!==y)throw Error("suffix alias");
     map.set(z,y);
   }
   const u=1<<(s-1);if((numbers[u]-numbers[0])%(q/2)!==0)throw Error("sharpness");
   pairs+=numbers.length;
 }
}
if(boards!==84||words!==131068||pairs!==1966080)throw Error('counts');
console.log({boards,words,pairs});
~~~
