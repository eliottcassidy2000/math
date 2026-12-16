# The exact donor-clock transition from three shores to five

Work in the additive reduction of a marked donor chart: \(B=1\bmod q\), so every tournament arrow \(u\to v\) requires \(z_v-z_u\bmod q\) to be a digit in \(0,\ldots,m\). Let \(5m/2\le q\le3m\) and \(\delta=3m-q\). The modulus can be an integer here; the lift statement below uses the prime-power coefficient chart. This extends the [component-gap law at 3m](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3014b433bce84e5ce1d3573e036d577447546802/sources/bombieri-lang-wide-alphabet-unipotent-component-gap-law.md) and its [random tournament census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/94fe45ba02e9ccad3ff935a5ce15e54c21fa3a39/sources/bombieri-lang-wide-donor-random-tournament-two-scale-law.md). The [seven-clock example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d6a27fc7f523cceb1e62d1d2f6615b406105ce27/sources/bombieri-lang-seven-clock-wrapped-donor-arbitrary-depth-source-gate.md) has \(q/m=7/3\), below the regime of this theorem.

**Classification.**

* Every unwrapped labeling is an ordered component-height labeling, as in the earlier result.
* Every wrapped labeling for \(5m/2<q\le3m\) has three cyclically oriented shores. If their internal strong-component counts are \(c_0,c_1,c_2\) and \(C=c_0+c_1+c_2\), the exact number of wrapped labelings is \(\binom{\delta+C-1}{C-1}\). A board without those three shores has no such labelings.
* At \(q=5m/2\) the same three-shore law still holds. A **new, disjoint** sector appears: a blow-up of the regular five-vertex tournament, with exactly five equally spaced occupied phases. Every such frozen board has one extra labeling. If \(q\) is a power of 5 this five-phase labeling cannot lift by even one 5-adic digit in the donor equations.

Thus \(3\to5\) is an exact change in the permitted carrier, not a change in the count of free copies of a label. It occurs in this arithmetic circle model, not by identifying Petersen with a Platonic skeleton.

## The three-anchor geometry

Since \(q>2m\), distinct occupied phases have at most one allowed comparison direction. Their quotient is a tournament. If it is transitive, its source puts every phase in a single interval of length \(m\), giving the unwrapped case. Otherwise take three phases in directed cyclic order \(a_0,a_1,a_2\). Their consecutive cyclic gaps are \(g_i=m-d_i>0\), where \(d_i\ge0\) and \(\sum d_i=\delta\).

A point on the arc from \(a_i\) to \(a_{i+1}\) is automatically close enough to compare to its two endpoints. To compare with the third anchor it must lie within \(d_{i+2}\) of the left endpoint **or** within \(d_{i+1}\) of the right endpoint (indices modulo three). Thus all phases are in three separate blocks: block \(i\) extends at most \(d_i\) left and \(d_{i+2}\) right of its anchor. Each block has width at most \(\delta\).

For an edge between block \(i\) and block \(i+1\), its clockwise distance lies between \(m-\delta\) and \(m+d_i\). The reverse distance is at least \(2m-\delta-d_i\). If \(\delta<m/2\) this exceeds \(m\), forcing all interblock arrows cyclically forward. At \(\delta=m/2\) a reverse arrow can exist only with \(d_i=\delta\) and the two extremes occupied. Those extremes, together with the three anchors, give the five phases \(0,s,2s,3s,4s\) after rotation, with \(s=m/2\). Any further phase strictly between \(js\) and \((j+1)s\) is at forbidden distance strictly between \(2s\) and \(3s\) from the phase \((j+3)s\). The quotient at the boundary is therefore exactly the regular tournament with steps 1 and 2 modulo 5.

In either cyclic sector the shore partition is unique up to cyclic rotation. A shore is a module: every outside vertex has uniform comparisons to it. The cyclic three-vertex tournament and the regular five-vertex tournament have no proper nonsingleton modules (for the latter, a pair at distance one or two already forces the closure to all five). A proper module of a blow-up cannot meet two parts: its quotient support would have to be a nontrivial module or all parts, and the all-parts case is impossible because every quotient vertex has both an in-neighbor and an out-neighbor. Thus any other such partition refines this one. This also separates the three- and five-shore cases. The circular order on the five quotient vertices is intrinsic: the closer successor is the one of the two out-neighbors that beats the other.

## Counting the labels, and the next digit

Within shore \(i\), order its heights on the line. The strongly connected components have \(c_i-1\) arbitrary nonnegative consecutive height gaps, totaling the shore width \(w_i\). Let \(h_i\) be the clockwise distance between the left edges of shores \(i\) and \(i+1\). The cross comparison is equivalent to \(h_i+w_{i+1}\le m\). Put \(d'_i=m-h_i-w_{i+1}\); then
\[
\sum_i d'_i+\sum_i w_i=\delta.
\]
Conversely every choice of these variables is valid: the blocks do not overlap since \(h_i-w_i\ge m-\delta>0\). There are \(C-3\) internal gaps and three \(d'_i\), giving the stated binomial coefficient. The labels determine the differences and hence the phase chart up to common rotation, so division by an extra rotational factor is not needed. Each label has \(q\) scalar lifts at this additive stage.

For the new boundary take \(q=5^k=5m/2\), \(s=5^{k-1}\), and any \(B\equiv1\bmod5^k\). The length-five circuit uses the step-one digit \(s\) on every edge. In order to lift it to the next digit the root would have to satisfy
\[
(1-B^5)z_o=B(1+B+B^2+B^3+B^4)s\pmod{5^{k+1}}.
\]
The left side is zero modulo \(5^{k+1}\); the right has valuation exactly \(k\) since the geometric factor has valuation one. Thus the quintic phase label dies at the next digit. This retains the label, rather than allowing a different phase chart after lifting.

The random-tournament contribution of the new quintic carrier alone starts at
\[
n(n-1)(n-2)(n-3)\,2^{-(4n-10)}+O(n^5\,2^{-5n}).
\]
Indeed one large shore and four ordered singleton shores force \(4(n-4)+6\) cross arrows, with rotations removed by fixing the position of the large shore. For the remainder, if \(j\ge5\) vertices lie outside the largest shore, there are \(O(\binom nj4^j)\) choices and \(j(n-j)\) forced comparisons; for \(j>n/4\) use at least \(n^2/8\) forced comparisons. So the fifth cyclic carrier only appears at the fourth rare scale in the same sense as the earlier census. This is a donor-chart statistic, not a height bound.

Archive bridges: the [65 Moore/Pythagorean distinction](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7) motivates separating the new carrier from the old carrier with more orientations; [ternary Pollock densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) separate finite residue coverage from lifting or representing integers; and the [Collatz-27 inverse-clock comparison](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) distinguishes a shared cyclic size from a shared operation.

## Finite supplement

The replay enumerates every normalized phase assignment and every compatible orientation for several sizes on both thresholds, and independently counts the ordered and three-/five-shore labelings on each frozen board.

```js

function check(n,m,q){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const A=Array(1<<E.length).fill(0),v=Array(n).fill(0);
 const md=x=>(x%q+q)%q;
 function assignments(i){
  if(i<n){for(let x=0;x<q;x++){v[i]=x;assignments(i+1);}return;}
  let mask=0;const F=[];
  for(const [k,[i,j]] of E.entries()){
   const a=md(v[j]-v[i]);if(a===0)F.push(1<<k);
   else if(a<=m){}
   else if(q-a<=m)mask|=1<<k;
   else return;
  }
  for(let s=0;s<1<<F.length;s++)A[F.reduce((t,f,i)=>t|((s>>i&1)?f:0),mask)]++;
 }
 assignments(1);
 const C=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v);};
 const expected=[];
 for(let O=0;O<A.length;O++){
  const T=Array.from({length:n},()=>Array(n).fill(false));E.forEach(([i,j],k)=>{if(O>>k&1)T[j][i]=true;else T[i][j]=true;});
  const scc=W=>{
   const R=T.map(a=>a.slice());for(const i of W)R[i][i]=true;
   for(const k of W)for(const i of W)for(const j of W)R[i][j] ||= R[i][k]&&R[k][j];
   return W.filter(i=>!W.some(j=>j<i&&R[i][j]&&R[j][i])).length;
  };
  const c=scc([...Array(n).keys()]);let k=C(m+c-1,c-1),cycles=0;
  for(let x=0;x<3**(n-1);x++){
   const Z=[0,...Array.from({length:n-1},(_,i)=>Math.floor(x/3**i)%3)];
   if(new Set(Z).size!==3||E.some(([i,j])=>Z[i]!==Z[j]&&(T[i][j]?((Z[j]-Z[i]+3)%3!==1):((Z[i]-Z[j]+3)%3!==1))))continue;
   const d=[0,1,2].reduce((v,z)=>v+scc(Z.map((t,i)=>[t,i]).filter(([t])=>t===z).map(a=>a[1])),0);
   k+=C(3*m-q+d-1,d-1);cycles++;
  }
  if(cycles>1)throw Error('three shore uniqueness');
  if(n===5&&q*2===5*m&&T.every(row=>row.filter(Boolean).length===2))k++;
  if(A[O]!==k)throw Error(JSON.stringify({n,m,q,O,actual:A[O],k,cycles}));
  expected.push(k);
 }
 return expected.reduce((s,t)=>s+t,0);
}
const census=[[4,2,5],[5,2,5],[5,2,6],[5,3,8],[5,4,10],[5,4,11],[5,4,12]].map(args=>check(...args));

if(census.join()!=='408,5128,4064,8224,15808,13264,12224')throw Error('census');
```
