# Exact finite cut margin of the anchored Rule 30 tournament tower

[Fermat's stationary-current lifting theorem](fermat_rule30_infinite_stationary_current_cut_margin_20261211.md) reduces the optimal relative margin to incoming/outgoing cut-capacity ratios. For the uniform \(N\)-vertex stages of the [nested Rule 30 tournament](fermat_rule30_nested_odd_tournament_20261211.md), the previously observed value is exact:
\[
 \gamma_*(N)=\frac{1}{N-2}\qquad(N=3,5,7,\ldots).
\]
In fact every cut has at least the size of its smaller side in *each* direction. For actual Rule 30 stages of order \(N\ge9\), the only minimizing cut, up to complement, isolates the newest marker. The statement is about relative traffic on these finite stages, not about the infinite margin, which is zero as Fermat showed.

## Two anchors certify all the cuts

Write \(N=2m+3\), with directed seed triangle \(z,u,v\), \(z\to u\to v\to z\), and pairs \((x_i,y_i)\), \(1\le i\le m\). The only structural facts used for the cut lower bound are:
- every pair has \(x_i\to y_i\);
- every \(y_i\) beats all seed vertices;
- both \(z,u\) beat every \(x_i\).

The last assertion reads the first two left-front bits. In the Rule 30 width convention \(b_j(t)=r_t(-t+j)\), the border is \(b_0(t)=1\) and \(b_1(t)=1\) once \(t\ge1\); the latter is reset by \(b_0\) at every step. No other interpair or data comparison is needed to bound the cuts.

Let \(S\) be a smaller side, \(s=|S|\le m+1\), and let it contain \(c\) complete pairs, \(a\) data-only pairs, \(b\) marker-only pairs, and \(d\) seed vertices, so \(s=2c+a+b+d\). The complement contains \(m-c-a\) data vertices and \(m-c-b\) markers.

1. **Neither \(z\) nor \(u\) in \(S\).** The two anchors send \(2(c+a)\) arcs to the data in \(S\); the \(b\) split pairs with marker in \(S\) add \(b\) incoming arcs. If \(v\in S\) the seed cut adds one. This totals at least \(s\). Dually, markers in \(S\) send \(2(c+b)\) arcs to the anchors, split data in \(S\) send \(a\) more to their mates, and the seed contributes \(d\); again at least \(s\).
2. **Exactly one of \(z,u\) in \(S\).** One outside anchor sends \(c+a\) arcs to inside data, \(b\) split pairs add incoming arcs, all \(m-c-b\) outside markers point to the inside anchor, and the seed cut adds one. The total is \(m+a+1\ge s\). In the other direction count the \(c+b\) markers pointing to the outside anchor, \(a\) split pairs, \(m-c-a\) arcs from the inside anchor to outside data, and one seed arc. This yields \(m+b+1\ge s\).
3. **Both \(z,u\) in \(S\).** All outside markers point to both anchors and the \(b\) split pairs add incoming arcs, giving \(2(m-c-b)+b=2m-s+a+d\ge s\), since \(d\ge2\). In the other direction the anchors reach all outside data and \(a\) split pairs add outgoing arcs, giving \(2(m-c-a)+a=2m-s+b+d\ge s\).

All counted witnesses in a given direction are distinct. Thus, of the \(s(N-s)\) arcs across the cut, the smaller directed count is at least \(s\). When \(N\ge3\) their ratio is at least \(1/(N-s-1)\ge1/(N-2)\). Uniform pair capacities cancel. The newest marker has one incoming arc, from its mate, and \(N-2\) outgoing arcs, so it attains the bound. The initial seed triangle has margin 1.

For \(N\ge5\), any minimizing cut must have \(s=1\), and the isolated vertex must have a semidegree equal to one. The newest marker is the only indegree-one vertex: every older vertex gained an incoming arc from it, and every data vertex has at least the two anchors incoming. No other marker has outdegree one, since it beats the entire seed. For \(N\ge9\) neither anchor nor \(v\) has outdegree one: \(v\to z\) and \(v\to x_1\). Data at time \(t\ge2\) beats \(v\) as well as its mate, since \(b_2(2)=0\) and \(b_2(t)\) stays zero. The first data vertex beats its mate and also \(x_3\), read from the fourth bit of \(1101111\). This proves the uniqueness for \(N\ge9\).

The same lower cut bound holds for any replacement of the non-anchor comparisons preserving the three listed properties. Exact attainment requires a vertex of semidegree one; it persists when the extra comparisons still make the newest marker beat all older vertices. This supplies a Markov-current margin by Fermat's cut criterion, without requiring a model of the moving center bit.

## Archive transfers

- [THM-810 stationary and unit-current cut formulas](https://github.com/eliottcassidy2000/math/commit/acd437d82419d75f521bfa7234eeef89ebf3d494): preserve the directed cut count, not merely the number of graph neighbors. Its metagraph walk is not the Markov chain here.
- [THM-4601 two-anchor reduction](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f): keep two synchronized fixed readouts before exposing the remaining variable branches. Here two immutable left bits, not the moving center, make the three-case counting argument possible.
- [THM-4655 cut-vertex balance certificates](https://github.com/eliottcassidy2000/math/commit/914f5bd081d2d01853453051fa0fc3b712eec461): distinguish witnesses from outside the cut and local matched witnesses. No Hamilton-path balance statement is needed.

The replay checks all 349,515 smaller-side cuts through order 19, uniqueness in the stated range, and the exact prefix-score consequences for 1,400 seeded non-Rule-30 replacements. It verifies the assertion with and without the dynamical source of the unconstrained arcs.

```js
function make(m,random){
 const n=2*m+3,d=Array(n).fill(0);
 const edge=(a,b)=>d[a]++;
 edge(0,1);edge(1,2);edge(2,0);
 let row=[1];
 for(let i=1;i<=m;i++){
  row=Array.from({length:2*i+1},(_,j)=>(row[j-2]||0)^((row[j-1]||0)|(row[j]||0)));
  const x=2*i+1,y=x+1;
  if(row[0]!==1||row[1]!==1)throw Error("anchor");
  for(let j=0;j<x;j++){
   edge(y,j);const q=j<2?1:random?random():row[j];
   if(q)edge(j,x);else edge(x,j);
  }
  edge(x,y);
 }
 return d;
}
function prefix(d){
 const n=d.length,srt=d.slice().sort((a,b)=>a-b);
 let lo=0,hi=0;
 for(let k=1;k<=Math.floor(n/2);k++){
  lo+=srt[k-1];hi+=srt[n-k];
  if(lo-k*(k-1)/2<k||k*(n-k)-hi+k*(k-1)/2<k)throw Error("prefix bound");
 }
}
let cuts=0;
for(let m=0;m<=8;m++){
 const d=make(m), n=d.length, N=1<<n, sizes=new Uint8Array(N), sum=new Int32Array(N);
 prefix(d);
 for(let S=1;S<N-1;S++){
  const l=S&-S,i=31-Math.clz32(l);sizes[S]=sizes[S^l]+1;sum[S]=sum[S^l]+d[i];
  const s=sizes[S];if(s>n/2)continue;
  const out=sum[S]-s*(s-1)/2, inside=s*(n-s)-out;
  if(Math.min(out,inside)<s)throw Error("cut");
  if(n>=9&&(Math.min(out,inside)*(n-2)===Math.max(out,inside))!==(s===1&&i===n-1))
   throw Error("equality");
  cuts++;
 }
}
let state=81591341;
const rand=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state>>>31;};
let trials=0;
for(let m=1;m<=70;m++) for(let j=0;j<20;j++){prefix(make(m,rand));trials++;}
console.log(JSON.stringify({cuts,trials}));
```
