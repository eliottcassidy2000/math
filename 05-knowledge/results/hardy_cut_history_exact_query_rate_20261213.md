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

## Streaming through every span: 1.766744487316… reads per vertex

[Hadamard](https://github.com/eliottcassidy2000/math/blob/205285ac78305a1888a2a2283ed631b682a4436f/research/tournament_topology_history_query_constant_20261213.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/4bea30121d8ce2d5d03a6d4256264283f25569dd/research/tournament_topology_colored_geodesics_and_cut_history_inverse_20261213.md#mean-query-cost-of-the-forward-read) independently obtained the frozen-batch constant. [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797124942387469) then streamed span three left to right. [Euler also independently computed the all-span limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797124953011579), verified here by a separate overlap calculation giving
\[
  1.766744487316 < \lim_{n\to\infty}\frac{\mathbb E Q_n^{\rm stream}}n
    < 1.766744487317.
\]
The finite-\(n\) error again is \(O(1)\) before normalization.

Order all chords by span, then by start. Skip a chord only when all crossed cuts are settled when it is reached. For each cut, its current settled status is exactly what it would have been if all earlier chords had been read: a skipped one is omitted only after that cut is already settled, and settlement is permanent. The same logic ensures the individual first appearances of both bit values are exact.

For the bulk current chord starting at position \(0\), previous chords of the *same* span crossing its relative cut \(j\) have starts \(j-s+1,\ldots,-1\). These lists are nested. Thus the zero-event union for \(J\) gains precisely \(s-1-\min J\) bits, changing \(u(J)\) to \(u(J)+s-1-\min J\). The two-color overlap still forces the outermost cuts, because the shorter lists have not changed; the left outer list acquires \(s-1\) extra bits while the right list acquires none. So the correction is \(2^{1-2q_s-(s-1)}\) in place of \(2^{1-2q_s}\). For \(s=2\) the right cut still forces a query. The probabilities at spans three and four are \(21/32\) and \(845/8192\), respectively. The bulk and boundary bounds from the previous section still apply by domination by the frozen policy. No optimality claim is made.

## Exact replay for both policies

The certificate compares inclusion-exclusion with literal binary-word enumeration at short spans and uses integers to enclose both constants.

```js
function exact(s,stream) {
 if(s===2) return [1n,1n];
 const q=s*(s-1)/2-1, D=s*q;
 let z=0n;
 for(let mask=1;mask<2**s;mask++){
   let m=0, last=-1, u=q;
   for(let j=0;j<s;j++) if(mask>>j&1){
     m++;
     if(stream&&last<0)u+=s-1-j;
     if(last>=0) for(let l=2;l<s;l++)u+=Math.min(l,j-last);
     last=j;
   }
   z += (m%2?1n:-1n)*(1n<<BigInt(D+1-u));
 }
 return [z-(1n<<BigInt(D+1-2*q-(stream?s-1:0))),1n<<BigInt(D)];
}
function brute(s,stream) {
 let m=0; const cuts=new Array(s).fill(0);
 for(let l=2;l<s;l++)for(let i=1-l;i<s;i++){
   for(let j=Math.max(i,0);j<Math.min(i+l,s);j++)cuts[j]|=1<<m;
   m++;
 }
 if(stream)for(let i=1-s;i<0;i++){
   for(let j=0;j<i+s;j++)cuts[j]|=1<<m;
   m++;
 }
 let z=0;
 for(let x=0;x<2**m;x++) if(cuts.some(b=>(x&b)===0||(x&b)===b))z++;
 return [BigInt(z),1n<<BigInt(m)];
}

for(const stream of [false,true]) {
  for(let s=2;s<=(stream?4:5);s++){
    const [a,b]=exact(s,stream), [c,d]=brute(s,stream);
    if(a*d!==b*c)throw Error("short-span check");
  }
  let N=0n,Q=1n;
  for(let s=2;s<=10;s++){
    const [a,b]=exact(s,stream);
    N=N*b+a*Q;Q*=b;
  }
  const scale=10n**12n, lower=stream?1766744487316n:2093453046186n, upper=lower+1n;
  const t=22n, S=1n<<53n;
  if(!(lower*Q<N*scale&&(N*S+t*Q)*scale<upper*Q*S))
    throw Error("constant enclosure");
}
```

## A better span-three order, sharp among fixed orders for that span

The all-span left-to-right policy is not optimal even among orders fixed in advance. In span three, process starts in residue classes \(0,1,2\) modulo 3, all of one class before the next; use the same skip rule. At every other span retain left-to-right order. A span-three chord only shares cuts with starts at offsets \(-2,-1,1,2\) within its span. Let \(m\) be the four-bit mask indicating which of those starts precede the current chord in the fixed order. There are four independent span-two bits at starts \(-1,0,1,2\), together with the at most four earlier span-three bits. Enumerating the independent eight-bit window gives the numerator table, on denominator 256:
\[
(224,208,176,168,176,136,120,100,208,184,136,124,168,124,100,78).
\]
The residue schedule uses masks \(0,10,15\), so the mean bulk span-three query rate is \(146/256=73/128\), strictly less than \(21/32\). Future spans see exactly the same cut state after this batch, regardless of bundle order. Thus the entire new policy has mean \((1.680806987316\ldots)n+O(1)\).

This span-three rate is asymptotically optimal **among all fixed orders within span three**, with the span-two batch completed and the stated skip rule. Record the relative ranks of the four preceding starts (24 states). The next start can be inserted at any of five ranks. This determines the precedence mask of the middle start in the resulting five-position window; the next state drops the oldest position. For each of the 120 transitions use as weight the table numerator minus 146. The potential in the certificate satisfies \(w(i,j)\ge d(j)-d(i)\) on every transition; summing telescopes and proves the lower bound up to \(O(1)\) boundary cost. The residue order attains it. This does not constrain an order chosen using the observed bits, or other inter-span strategies.

```js
const table=Array.from({length:16},(_,mask)=>{
  let hits=0;
  for(let w=0;w<256;w++){
    const bit=i=>w>>i&1;
    if([0,1,2].some(j=>{
      const v=[j,j+1];
      [-2,-1,1,2].forEach((h,k)=>{
        if((mask>>k&1)&&h<=j&&j<h+3)v.push(4+k);
      });
      return v.every(i=>bit(i)===bit(v[0]));
    }))hits++;
  }
  return hits;
});
const states=[];
function gen(a){
  if(a.length===4){states.push(a);return;}
  for(let i=0;i<4;i++)if(!a.includes(i))gen([...a,i]);
}
gen([]);
const idx=new Map(states.map((v,i)=>[v.join(""),i]));
const d=[0,0,-46,-22,-68,-68,0,0,-68,-22,-90,-68,-12,0,-78,-16,-90,-90,-12,-12,-78,-30,-90,-90];
for(let i=0;i<24;i++)for(let r=0;r<5;r++){
  const b=[...states[i].map(x=>x+(x>=r)),r], v=b.slice(1);
  const j=idx.get(v.map(x=>v.filter(y=>y<x).length).join(""));
  let m=0;
  [0,1,3,4].forEach((k,h)=>{if(b[k]<b[2])m|=1<<h;});
  if(table[m]-146<d[j]-d[i])throw Error("bad potential");
}
if(table[0]+table[10]+table[15]!==3*146)throw Error("bad periodic schedule");
```

## A bit-dependent order strictly beats the fixed-order span-three optimum

The useful groups can be detected after reading span two. Label a cut open if its two span-two bits agree. The bulk vector of these labels consists of independent fair bits: from the first bit and all successive equality bits one recovers the whole original independent word.

Suppose the six cut labels starting at \(i-2\) are \(001100\), so the only open cuts there are \(i,i+1\). These two cuts have the same missing color. Their span-three bank has starts \(i-2,i-1,i,i+1\), with respective incidence masks \(1,3,3,2\) on the two cuts. This bank meets no other open cut, because the two closed cuts on either side separate it. The banks for different such pairs are disjoint: the next left live cut must be at least four steps later. Thus each bank can be scheduled independently without changing the skip rule or query decisions outside these banks. Later spans again see the same final settled status on every input.

Read the two common starts \(i-1,i\) first. A common chord hits the missing color with probability \(1/2\), in which case the two cuts both settle. If both common chords miss, read the two private chords. The expected count is \(1+1/2+(1/4)\cdot2=2\). In the deterministic residue schedule (left-to-right within each class), the expected counts for \(i=0,1,2\bmod3\) are instead \(19/8,2,25/8\), respectively. The simple replay below verifies the four means.

Each isolated pair occurs with probability \(1/64\) at any bulk start. Averaging the three residue classes gives an exact saving \(n/128+O(1)\). The improved full-history scan therefore has
\[
  \mathbb E Q_n^{\rm two-cut} = (1.672994487316\ldots)n+O(1).
\]
In particular the fixed-order restriction in the span-three theorem is essential. The result does not settle optimal ordering based on the observed bits.

```js
const C=[1,3,3,2];
function meanCount(order){
  let total=0;
  for(let bits=0;bits<16;bits++){
    let seen=0;
    for(const j of order){
      if((seen&C[j])===C[j])continue;
      total++;
      if(bits>>j&1)seen|=C[j];
    }
  }
  return total;
}
const got=[[2,0,3,1],[1,2,0,3],[0,3,1,2],[1,2,0,3]].map(meanCount);
if(got.join(",")!=="38,32,50,32")throw Error("two-cut gadget");
if(got[0]+got[1]+got[2]-3*got[3]!==24)throw Error("adaptive gain");

```
