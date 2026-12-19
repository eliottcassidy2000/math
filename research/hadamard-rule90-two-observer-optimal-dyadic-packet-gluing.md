# Exactly two adjacent Rule 90 shell packets recover a finite disturbance

For a public finite perturbation supported in [-D,D], D≥1, the last D ticks of a sufficiently large dyadic shell at observer 0 and the last D+1 ticks of the same shell at observer 1 determine the entire perturbation. **Exactly 2D+1 raw cell reads** are used, the information-theoretic minimum. This follows from [the fixed-site boundary formula](https://github.com/eliottcassidy2000/math/blob/dd43764cea010f2bae6ffecb90896f1e88e6bb66/research/cauchy-rule90-finite-disturbance-dyadic-packets.md) and its [exact Pascal inverse](https://github.com/eliottcassidy2000/math/blob/b8e5aa72d7ad52bc14c5fe75ad4b463b3bfec0ca/research/hadamard-rule90-dyadic-packet-inverse-and-full-jordan-chains.md). The input here is a finite perturbation of an additive cellular automaton; no stationary Rule 30 or prime-gap conclusion is asserted.

## The two reflection paths

Inverting a shell packet at c gives e_(c+d) XOR e_(c−d) at every positive distance d from that observer. Each such bit is a marked edge between reflected locations. Build the graph of the two reflections x↦−x and x↦2−x, excluding fixed loops. There are exactly two infinite rays:
```
0, 2, −2, 4, −4, 6, …
1, −1, 3, −3, 5, −5, …
```
The side of each ray inside [-D,D] is an initial segment, ending in one edge to a known outside zero. Starting from the two zeros and walking backward along the two rays recovers each vertex bit by XOR. No edge report is duplicated or ignored. Since there are 2^(2D+1) possible marked disturbances, fewer than 2D+1 binary reads cannot distinguish them all, even with adaptive choices. The argument also works on an arbitrary translated interval using the adjacent observers nearest its midpoint (with a one-point interval read directly if needed).

For partial information specified in *folded edge bits*, the exact remaining dimension is the number of connected components not connected to an outside zero. An entire raw packet may be inverted to obtain its folded bits, but an arbitrary subset of raw times is not identified with an arbitrary subset of folded edges.

## Whole-packet faults

Take r distinct observers and at each collect its full shell packet, in a common sufficiently large shell. The observer sees a zero packet exactly when the disturbance is symmetric under its reflection (the fixed center cell may be arbitrary). A nonzero finite disturbance is symmetric about at most one point: two different reflections compose to a nontrivial translation, incompatible with finite support.

Hence two distinct disturbances differ on at least r−1 observer blocks. This is exact when at least one observer belongs to the allowed support interval, since a single pulse at that point vanishes in precisely its own packet. If every observer is outside the interval, every nonzero perturbation differs at all r blocks, so the distance is r. Thus for observers inside the interval, the exact condition to correct e whole-packet errors and s flagged missing packets is r≥2e+s+2, whenever that many distinct observers exist. The statement prices corruption of entire reports, not independent errors on individual raw cells.

The geometry is the same distinction as a marked overlap versus equal local ranks: one observer loses its reflection-symmetric half; two axes glue that half back by an actual path with a known boundary value. It does not give an integer lifting theorem for Gilbreath's moving wall.

## Replay of the raw sampled map

```js
function check(D){
 const N=2*D+1,cols=Array.from({length:N},()=>0n);
 for(let x=-D;x<=D;x++){
  let i=0,v=0n;
  for(let c=0;c<=1;c++)for(let q=1;q<=D+c;q++){
   const k=Math.abs(x-c),a=(k-q)/2;if(a>=0&&Number.isInteger(a)&&!(a&(q-1)))v|=1n<<BigInt(i);i++;
  }
  cols[x+D]=v;
 }
 let B=new Map();
 for(let x of cols)while(x){let b=x&-x;if(B.has(b))x^=B.get(b);else{B.set(b,x);break;}}
 if(B.size!==N)throw Error([D,B.size]);
}
for(let D=1;D<=64;D++)check(D);
```
