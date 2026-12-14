# Nine comparison equations force degree three

In the [six-wire polarized interface](https://github.com/eliottcassidy2000/math/blob/0320ff383f3eaa2e30e3d3e02ccee2f09aa0f473/research/fermat_gilbreath_cap14_polarized_blind_erasure_20261214.md), there are exactly two successful default masks, 7 and 56. **The minimum Boolean polynomial degree at width six is exactly three.** The prior result supplies a cubic at 7. For each default, the following nine required edges give a certificate against *every* quadratic.

| Default mask | Pair of observed six-bit word masks, least significant first |
|---|---|
| 7 | (3,61), (19,63), (19,53), (19,45), (1,49), (1,53), (1,17), (49,55), (47,55) |
| 56 | (17,61), (19,60), (1,48), (0,49), (49,55), (49,54), (43,55), (42,55), (16,19) |

For any monomial of degree at most two, evaluate it at the endpoints of all nine edges and XOR the eighteen values. The answer is zero. For a successful checksum, on the other hand, each edge contributes one, so the XOR is one. These are comparison equations, not necessarily a graph cycle: cancellations use the quadratic *feature vectors* of words. Thus the mark itself prices the change from the known-erasure quadratics to a blind checksum at six wires. As before this is a capped interior shape statement.

Replay with `E`, `X`, and `witness` from the previous note:
```js
for (const [f,C] of [[7,[[3,61],[19,63],[19,53],[19,45],[1,49],[1,53],[1,17],[49,55],[47,55]]],[56,[[17,61],[19,60],[1,48],[0,49],[49,55],[49,54],[43,55],[42,55],[16,19]]]]) {
 const A=[0,1,2,4,8,16,32], graph=new Set();
 const word=u=>witness.reduce((s,p,i)=>s+(X[u][p]<<i),0);
 for(const [u,v] of E)for(const a of A)for(const b of A){
   const x=(word(u)&~a)|(a&f), y=(word(v)&~b)|(b&f);
   graph.add([Math.min(x,y),Math.max(x,y)].join());
 }
 if(C.length!==9||!C.every(e=>graph.has(e.join())))throw Error('edge');
 for(let m=0;m<64;m++){
   if(m.toString(2).replace(/0/g,'').length>2)continue;
   if(C.reduce((s,[a,b])=>s^Number((a&m)===m)^Number((b&m)===m),0))throw Error('monomial');
 }
}
```
