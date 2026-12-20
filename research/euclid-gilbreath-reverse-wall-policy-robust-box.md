# Reverse the two-hop wall test to get a large robust starting box

[The two-hop envelope](https://github.com/eliottcassidy2000/math/blob/8664305fedef03e3e84a1780548627c701861089/research/cauchy-gilbreath-two-hop-envelope-prime-wall-20000.md) uses one-hop parity tolls and the reverse triangle bound for a shared middle input. [Weil's fixed-band test](https://github.com/eliottcassidy2000/math/blob/73350853cc1d416ceea27f4428433baad86ec60e/research/weil-gilbreath-two-row-boxes-robust-wall-4096.md) certifies a rectangular family chosen beforehand. Instead, choose the hop at each cell on the real prime prefix, then run that named strategy backwards to construct the **largest allowable rectangular box for the fixed strategy**. No interior magnitudes are needed, either when constructing the box or when verifying it.

Fix the starting parity word and propagate Rule 90 in the forward-shift coordinates, P(t+1,j)=P(t,j) XOR P(t,j+1). For hop s=1 or 2 from cell (t,j) use the upper bound
     
    max(U(t−s,j)−P(t−s,j+s), U(t−s,j+s)−P(t−s,j)).

It is valid for s=1 by the sibling identity, and for s=2 because ||a−b|−|c−b||≤|a−c|. Let the strategy at a cell choose the smaller of these upper bounds on the original prime input (take s=2 at equality). **Freeze that hop choice, not the operand values.**

Now demand wall bound P(t,0) at every t in the panel. In reverse time, if a cell demands upper bound v and its frozen hop is s, require the two parents to be at most v plus their respective sibling parity tolls. Where several demands land on the same cell, take their minimum. The resulting top caps b_j are sufficient for every positive input of the fixed parity satisfying h_j≤b_j.

There is also exact maximality for this strategy: once the hops are fixed the value of the bound at a wall cell is the maximum, over paths allowed by those hops, of a named starting value minus its path toll. Each starting column contributes just its cheapest such path to that constraint. Taking the minimum over wall constraints gives exactly b_j. Therefore exceeding b_j forces failure of the frozen-strategy *bound* at some wall cell, irrespective of other starting magnitudes. It need not force a failure of the underlying Gilbreath wall, or of a better strategy.

## Actual initial parity, adversarial magnitudes

Use 4,501 half-gaps beginning at the gap from 3 to 5. The original upper trajectory stays binary, so the strategy exists. The reverse pass allows 3,741 of 4,501 positions to increase above their original value; the remaining 760 are tight in that direction. The largest independently allowable cap is **1,111**. Counting positive values of the appropriate parity in each interval gives a product with **17,765 binary digits** (base-2 log approximately 17,764.40); even capping every gap at 50 leaves log₂ size about 13,590.25. Direct replay from the top of the whole box verifies each wall bound, with no interior magnitude data. These are adversarial integer tapes, not a population of consecutive-prime windows.

The question for an infinite proof is now a comparison of the actual adjacent-prime gaps against a usable family of caps, or a way to choose compatible strategies as the prefix expands. Choosing the strategy using the whole finite original tape does not establish such renewal.

## Replay

```js
const n=4500,M=55000,z=new Uint8Array(M),P=[];
for(let j=2;j<M;j++) if(!z[j]){
 P.push(j); if(j*j<M) for(let i=j*j;i<M;i+=j) z[i]=1;
}
const seed=P.slice(2,n+3).map((p,j)=>(p-P[j+1])/2);
const par=[Uint8Array.from(seed,x=>x&1)],hop=[null],INF=32767;
let U=Int16Array.from(seed),V=null;
for(let t=1;t<=n;t++){
 const a=par[t-1],b=par[t-2],p=new Uint8Array(a.length-1),q=new Uint8Array(p.length),w=new Int16Array(p.length);
 for(let j=0;j<w.length;j++){
  const one=Math.max(U[j]-a[j+1],U[j+1]-a[j]);
  const two=t>=2?Math.max(V[j]-b[j+2],V[j+2]-b[j]):INF;
  q[j]=two<=one?2:1;w[j]=Math.min(one,two);p[j]=a[j]^a[j+1];
 }
 if(w[0]>1)throw Error(t);par.push(p);hop.push(q);[U,V]=[w,U];
}
let D=new Int16Array(1).fill(INF),E=new Int16Array(2).fill(INF);
for(let t=n;t>=1;t--){
 D[0]=par[t][0];const F=new Int16Array(D.length+2).fill(INF);
 for(let j=0;j<D.length;j++)if(D[j]<INF){
  const s=hop[t][j],p=par[t-s],a=s===1?E:F;
  a[j]=Math.min(a[j],D[j]+p[j+s]);a[j+s]=Math.min(a[j+s],D[j]+p[j]);
 }
 [D,E]=[E,F];
}
D[0]=par[0][0];
let total=1n,more=0;
for(let j=0;j<D.length;j++){
 if(D[j]<seed[j])throw Error([j,D[j],seed[j]]);
 more+=D[j]>seed[j];
 total*=BigInt((D[j]+par[0][j])>>1);
}
if(total.toString(2).length!==17765||more!==3741||Math.max(...D)!==1111)throw Error("box");
U=Int16Array.from(D); V=null;
for(let t=1;t<=n;t++){
 const p=par[t-hop[t][0]],w=new Int16Array(par[t].length);
 for(let j=0;j<w.length;j++){
  const s=hop[t][j],a=s===1?U:V,b=par[t-s];
  w[j]=Math.max(a[j]-b[j+s],a[j+s]-b[j]);
 }
 if(w[0]!==par[t][0])throw Error(t);[U,V]=[w,U];
}
```
