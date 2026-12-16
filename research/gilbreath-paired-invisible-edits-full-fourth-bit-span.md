# A fourth-bit interaction repairs the penultimate parity split

Let P = 2^d >= 8 be the number of sources in the frozen signed difference cone, and let F be its final integer coefficient row, in the positive path gauge. Four references are allowed: all positive, or a single negative at (P/2,0), (P−2,0), or (3P/4−1,0). In each case the binary span of the normalized mixed differences
\[
D_{g,h}=\frac{F(\{g,h\})-F(\{g\})-F(\{h\})+F(\varnothing)}8\bmod 2
\]
over pairs of individually mod-four-invisible gates is exactly all even masks on the P−2 interior sources. Thus its rank is P−3, including at the penultimate sign where the mod-eight linear reads have two separate index-parity blocks. This is a span of paired experiments (four board evaluations per mixed difference), not a claim that a single setting of edits delivers all fourth-bit masks on a fixed lower-bit fiber.

## The rule for two invisible gates

Put N=P−1. In forward coordinates g=(u,i), write S_g for its signed downstream sum, omitting its own sign. A gate is mod-four invisible iff S_g is even, or equivalently i is not a submask of N−u. In particular for an invisible gate u>0 and neither outer source belongs to its incoming mask M_g=z^i(1+z)^u over F2. If g=(u,i), h=(v,j), u<v, the path expansion gives
\[
D_{g,h} = [\binom{v-u}{i-j}\bmod2]\,[S_h/2\bmod2]\,M_g.
\]
The binomial is zero outside range; equal-layer pairs have zero response. Indeed a path through both gates contributes four times its signed weight to the mixed difference. Split at the two gates, factor out S_h, then reduce the remaining factors modulo two. Three or more invisible-gate edits in the expanded row carry at least sixteen, so the complete response to any subset of invisible gates modulo sixteen is its fixed-reference single edits plus eight times this quadratic interaction. This also identifies exactly the information absent from the mod-eight additive rule.

For the all-positive reference, h is active iff the unsigned downstream binomial has valuation exactly one. A lone negative (B,0) flips this activation iff v<B and j is a submask of B−v. Both formulas follow from the one-boundary Lucas test in Euler's midpoint note. Upper bound P−3 follows because M_g has even weight and contains no endpoint.

## Full rank by doubling

Write H=P/2. Lift an earlier gate and its later witness using (u,i) -> (2u,2i+e) with a common e=0 or 1. The bridge parity is unchanged. The downstream carry count is unchanged (one complementary argument gets the spare low bit). For the midpoint, the even lift inherits the midpoint activation at width H, and the odd lift inherits the positive activation. For the penultimate choice, the even lift sees a boundary at (H−1,0), the apex of the smaller cone: its mark does not change activation on invisible gates because exactly the invisible gates have an even number of paths to it. The odd lift sees no mark. Both penultimate lifts therefore inherit the positive activation. In these three references induction now gives the even-mask subspace separately on {2,4,...,P−4} and {3,5,...,P−3}.

Use the following three earlier gates and later witnesses to join those blocks and add the uncovered end-adjacent sources. Each displayed bridge has odd parity. For P>=16:

| earlier | positive witness | midpoint witness | penultimate witness |
|---|---|---|---|
| (1,1) | (5,1) | (3,1) | (3,1) |
| (1,3) | (2,2) | (2,3) | (2,2) |
| (1,P−3) | (5,P−7) | (5,P−7) | (3,P−5) |

For the first row, P−6 has valuation one, whereas P−4 is divisible by four and both marked references flip activation. In the second row, both binom(P−3,2) and binom(P−3,3) have valuation one; the chosen witness bypasses the mark in each signed case. In the last row the first two witnesses use binom(P−6,P−7)=P−6 and the midpoint cannot reach it. The penultimate witness uses binom(P−4,P−5)=P−4 but its activation flips by the boundary test. The earlier masks are the links 1–2, 3–4, and (P−3)–(P−2).

At P=8 the same three links work, and gates (2,2),(2,3) supply 2–4 and 3–5. For these two gates use (3,2) in the positive and midpoint references, and respectively (3,1),(3,3) in the penultimate reference. All five links form a spanning tree on the six interior sources.

This repairs the parity split found by [Ramanujan](https://github.com/eliottcassidy2000/math/blob/eb670e5567f0fd0e2d381217fc952bcc490b0f28/research/ramanujan-gilbreath-penultimate-sign-two-parity-blocks.md) and [Riemann](https://github.com/eliottcassidy2000/math/blob/05ed81bcc87f404ded7d34512ffd8589ccda273d/research/gilbreath-penultimate-sign-sharp-four-source-repair.md) by changing which precision and which comparisons are read. It extends [Euler's midpoint theorem](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md). It says nothing about prime-gap height bounds or realizability at the wall anchored at 2. 

## The central-blind reference also repairs at every width

For B=3P/4−1, the odd boundary coordinate preserves *both* doubled lifts of the same blind reference from H. Indeed B=2(3H/4−1)+1, so both low bits e pass the Lucas test and the preceding strict-layer condition is unchanged. The same three connecting source pairs work at P>=16, using exactly the positive witnesses in the table. For the two height-five witnesses, both j are odd and B−5 is even. For the height-two witness, B−2 is 1 modulo four, so j=2 fails the Lucas test. Thus these active witnesses keep their positive activation. For P=8, the single later gate (5,1) supplies the earlier masks {1,2}, {2,4}, {3,5}, {5,6}, and {1,2,3,4}; the first and last add to {3,4}. This proves rank P−3 even though the third-digit bank at this reference has the [strictly smaller rank P−2d](https://github.com/eliottcassidy2000/math/blob/4d1e3ca8e8c082604d03936d3f862c49e98e83cd/research/gilbreath-boundary-sign-two-pool-and-top-bit-seams.md).

## Exact replay (Node)

```js

const assert=require('node:assert/strict');
const sub=(a,b)=>a>=0&&b>=0&&(a&b)===a;
function wt(x){let r=0;for(;x;x&=x-1)r++;return r;}
function rank(v){
  const p=[];let r=0;
  for(let x of v)while(x){
    const i=x.toString(2).length-1;
    if(p[i]) x^=p[i]; else {p[i]=x;r++;break;}
  }
  return r;
}
function gates(P,B){
  const a=[];
  for(let u=1;u<P-1;u++)for(let i=1;i<P-1-u;i++){
    const n=P-1-u;if(sub(i,n))continue;
    let m=0n;for(let j=0;j<=u;j++)if(sub(j,u))m|=1n<<BigInt(i+j);
    const active=Number(wt(i)+wt(n-i)-wt(n)===1)^Number(u<B&&sub(i,B-u));
    a.push({u,i,m,active});
  }return a;
}
function row(P,B,edits){
  const a=Array.from({length:P},(_,i)=>Array.from({length:P},(_,j)=>+(i===j)));
  for(let u=1;u<P;u++)for(let i=0;i<P-u;i++){
    const s=((u===B&&i===0)!==edits.some(g=>g.u===u&&g.i===i))?-1:1;
    a[i]=a[i].map((v,j)=>(s*(v+a[i+1][j])+32)&15);
  }
  return a[0];
}
for(const P of [8,16,32,64])for(const B of [0,P/2,P-2,3*P/4-1]){
  const a=gates(P,B),q=[];
  for(const g of a){
    const h=a.find(h=>h.active&&g.u<h.u&&sub(g.i-h.i,h.u-g.u));if(!h)continue;
    q.push(g.m);
    if(P<=16){
      const f=row(P,B,[]),x=row(P,B,[g]),y=row(P,B,[h]),z=row(P,B,[g,h]);
      assert.deepEqual(z.map((v,i)=>(v-x[i]-y[i]+f[i]+32)&15),
        z.map((_,i)=>8*Number((g.m>>BigInt(i))&1n)));
    }
  }
  assert.equal(rank(q),P-3);
  console.log(P,B,rank(a.filter(g=>g.active).map(g=>g.m)),rank(q));
}
```
