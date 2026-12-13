# The cut-history query policy costs 2.093453046186… reads per spine vertex

[Euler's span-by-span query rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797124881378899) returns the entire two-sided cut history of a physical complement line with at most \(23n/4\) expected reads by [a union bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797124887636349). Here is the exact leading constant for the batched version of that rule:
\[
\mathbb E Q_n = \gamma n+O(1),\qquad
2.093453046186<\gamma<2.093453046187.
\]
Take an independent fair marked tiling and pair it with its complement. The sample induces a uniform physical line, and the policy is unchanged by swapping the two sides. It is not uniform sampling of unmarked tournament classes. The constant is for this policy, not an optimal adaptive-query lower bound.

## Rule and local probability

A chord of span \(s\) crosses \(s\) cuts. At the start of that span, query every such chord meeting a cut which has not yet seen both bit values among shorter chords. Process the whole batch, then advance. Any omitted chord crosses only already settled cuts and cannot affect their history, so the output is exact on every input.

For a chord far from either end of the spine, each of its cuts sees
\(q_s=\sum_{\ell=2}^{s-1}\ell=s(s-1)/2-1\) shorter chords.
The chord is queried iff at least one of the \(s\) cuts sees a monochromatic set of shorter chords. For \(s=2\) this is certain. For \(s\ge3\), label the cuts \(0,\ldots,s-1\) and let \(U_s\) be the event that at least one cut has all its shorter bits zero. For a nonempty selected set \(J=\{j_1<\cdots<j_k\}\), the union of its shorter chord sets has size
\[
u(J)=q_s+\sum_{a=2}^k\sum_{\ell=2}^{s-1}
                       \min(\ell,j_a-j_{a-1}).
\]
Indeed, at one length \(\ell\), the eligible starting positions at each cut form a consecutive interval of \(\ell\) positions. Each successive translated interval contributes its gap or its full length, whichever is smaller. Inclusion-exclusion gives
\[
\Pr(U_s)=\sum_{\varnothing\ne J\subseteq\{0,\ldots,s-1\}}
              (-1)^{|J|+1}2^{-u(J)}.
\]

When one cut has only zero bits and another only one bits, their sets of shorter chords must be disjoint. Two of these \(s\) cuts overlap on a span-\((s-1)\) chord whenever their distance is at most \(s-2\). So the only way to see both types of monochromatic cut is at the two outer cuts. Their bit sets are disjoint, and there are two possible color assignments. The exact bulk query probability is therefore
\[
p_2=1,\qquad p_s=2\Pr(U_s)-2^{1-2q_s}\quad(s\ge3).
\]
For example \(p_3=7/8\) and \(p_4=205/1024\).

## From bulk to expectation

For each span \(s\), only \(O(s)\) chords meet cuts where the infinite-spine count is not applicable; the total chord count differs from \(n\) by \(s\). Every cut crossed by a span-\(s\) chord, even at a boundary, has a crossing chord of each length from 2 through \(s-1\): take subintervals of the chord's own interval. Thus the probability of querying any of these chords is at most \(\min(1,s2^{3-s})\), whose product with \(O(s)\) is summable. This makes the total boundary and finite-length correction \(O(1)\). In the bulk \(p_s\le s2^{1-q_s}\); this yields an absolutely convergent sum \(\gamma=\sum_{s\ge2}p_s\), and after \(s=10\) its tail is bounded by \(22/2^{53}\) because successive majorants shrink at least by a factor \(1/2\).

The first two spans alone already cost \(1.875n+O(1)\) in this batch policy. A different algorithm can update during a batch, or infer unqueried bits from remembered constraints. Neither optimization is included in the constant.

## Exact replay

The certificate compares inclusion-exclusion with literal binary-word enumeration for spans 2 through 5 and uses integers to certify the displayed numerical interval.

```js
function exact(s) {
 if(s===2) return [1n,1n];
 const q=s*(s-1)/2-1, D=s*q;
 let z=0n;
 for(let mask=1;mask<2**s;mask++){
   let m=0, last=-1, u=q;
   for(let j=0;j<s;j++) if(mask>>j&1){
     m++;
     if(last>=0) for(let l=2;l<s;l++)u+=Math.min(l,j-last);
     last=j;
   }
   z += (m%2?1n:-1n)*(1n<<BigInt(D+1-u));
 }
 return [z-(1n<<BigInt(D+1-2*q)),1n<<BigInt(D)];
}
function brute(s) {
 let m=0; const cuts=new Array(s).fill(0);
 for(let l=2;l<s;l++)for(let i=1-l;i<s;i++){
   for(let j=Math.max(i,0);j<Math.min(i+l,s);j++)cuts[j]|=1<<m;
   m++;
 }
 let z=0;
 for(let x=0;x<2**m;x++) if(cuts.some(b=>(x&b)===0||(x&b)===b))z++;
 return [BigInt(z),1n<<BigInt(m)];
}
for(let s=2;s<=5;s++){
 const [a,b]=exact(s), [c,d]=brute(s);
 if(a*d!==b*c)throw new Error("short-span check");
}
let N=0n,Q=1n;
for(let s=2;s<=10;s++){
 const [a,b]=exact(s);
 N=N*b+a*Q;Q*=b;
}
const scale=10n**12n;
const lower=2093453046186n, upper=2093453046187n;
const t=22n, S=1n<<53n; // tail <= 2 * 11 * 2^(1-q_11)
if(!(lower*Q<N*scale&&(N*S+t*Q)*scale<upper*Q*S))
 throw new Error("constant enclosure");
```
