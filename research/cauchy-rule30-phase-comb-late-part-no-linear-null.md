# No linear combination removes the late Rule 30 source on arbitrary cut rows

Fermat's [stationary dyadic phase comb](https://github.com/eliottcassidy2000/math/blob/f9d3fb2732558e62624bb9de8b2d748da262b2e8/research/fermat-rule30-stationary-dyadic-phase-comb-rank.md) writes the center-phase parity as an inherited linear read plus a late-source contribution. For the ambient cut-row box, the split has an exact obstruction: **every nonzero linear combination of late phases is genuinely nonlinear in the cut row.** The proof uses actual Rule 30 continuation of four sparse rows, not freely chosen source injections. The fixed single-impulse cut is just one special row, so this does not exclude identities specific to that orbit.

## A two-site mixed difference on the causal boundary

From an arbitrary finite row Y let C_t(Y) be the center at time t under Rule 30, and fix t≥1. Take initial test sites t−1,t, with every other input zero. Write ∂_{t−1}∂_t for the XOR of the outputs on the four possible choices of these sites. Any earlier output C_s with s<t has this mixed difference zero, since it cannot see site t. At time t the mixed difference is one:

* With the site t−1 set to 0, compare the empty row to the single impulse at t. The latter has a leftmost 1 moving one cell left each time: the new leftmost cell has neighbors (0,0,1), which outputs 1. Thus its effect reaches the center at time t.
* With the site t−1 set to 1, compare the two rows differing only at t. The only potentially affected cell strictly left of t at time 1 is t−1. Its center input is 1, so the Rule 30 form a XOR (b OR c) does not depend on its right input. The two rows therefore agree strictly left of t after one update. The remaining discrepancy cannot reach the center by time t.

So ∂_{t−1}∂_t C_t=1. Since mixed differences of any linear or affine row functional vanish, subtracting the inherited Rule 150 term leaves the same certificate.

## Phase consequence

Take N a power of two, M<N another power of two, and form the M late phase parities for times 0≤t<N grouped modulo M. In a nonzero combination choose the largest t carrying a selected phase. It lies in [N−M,N−1], hence t≥1, with both witness sites in the radius-N cut box. Every smaller selected time gives zero mixed difference on the same sites; the top term gives one. In particular the M mixed-difference vectors obtained at t=N−M,…,N−1 form a triangular basis of the phase register. This proves full span of these **mixed differences**, not surjectivity of the late map, and proves that no nonzero linear phase functional can be absorbed into the inherited linear operator on every cut row.

The cut-row witness uses the same first-hit/endpoint distinction as [the false seam at width 47](cauchy-rule30-first-false-endpoint-return.md), now with a causal first arrival rather than a repeated reset. The [ordered rim ledger](https://github.com/eliottcassidy2000/math/commit/db559d6ace2c65c1b337cb5a3e44c26c149f10ae) retains an ordered nonlinear test on the moving edge; here the witness is stationary and tests the entire linear span of phase queries. The [affine Rule 30/Gilbreath atlas](fermat-wolfram-256-rule30-gilbreath-edge-atlas.md) supplies the inherited/late decomposition. Nothing here proves a center-column prize statement or the prime-2 boundary of Gilbreath.

```js
function center(t, left, right) {
 let y = new Uint8Array(2*t+5), o=t+2;
 y[o+t-1]=left; y[o+t]=right;
 const out=[y[o]];
 for(let s=1;s<=t;s++){
  const a=new Uint8Array(y.length);
  for(let j=1;j<y.length-1;j++)a[j]=y[j-1]^(y[j]|y[j+1]);
  y=a;out.push(y[o]);
 }
 return out;
}
for(let t=1;t<=256;t++){
 const rows=[[0,0],[1,0],[0,1],[1,1]].map(([a,b])=>center(t,a,b));
 for(let s=0;s<=t;s++)if(rows.reduce((a,r)=>a^r[s],0)!==+(s===t))throw Error([t,s]);
}
```
