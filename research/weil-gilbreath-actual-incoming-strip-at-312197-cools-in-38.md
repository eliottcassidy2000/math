# The actual incoming edge at 312,197 cools in 38 appends, not 51,534

[Cauchy's 17,177-wide cap-four guarantee](https://github.com/eliottcassidy2000/math/blob/6efe8e5b26de3e449833bf12fe77c69bbed1f71f/research/cauchy-gilbreath-real-prime-pulse-synchronizer-width-17177.md) imposes an entrance condition on a hypothetical strip. Check this against the actual old edge anchored at prime 2. The even part (the half-gap edge starting at 3) is **26,961 cells** wide and its initial height cap is **18**, not 4. The actual old-dependent part reaches cap 4 at time 33 (312,551). Its last hot cell is exactly at time 37 (312,583), at depth 37, with height 2. From time 38 (312,589) through 999,979 the whole moving old-dependent strip is binary. The one remaining slot of the anchored edge, the odd apex coming from prime 2, stays 1.

Here right-edge depths are shallowest first, with the current half-gap at depth zero; the old-dependent cells after t appends are at depths ≥t. The new-only cells may still contain heights above 1, so this does *not* say the full right edge becomes binary.

## Exact row audit

Compute absolute-difference rows of consecutive odd-prime half-gaps. Through 999,983 the entire row at depth 94 is binary. Every deeper even-row height in this same finite array is binary by closure. Therefore to check all the old-dependent cells it suffices to inspect depths d≤94 and times t≤d. If P is indexed from 3, with start index k, the cell for time t and depth d is row entry k+t−d−1. Track the actual odd apex from 2 along the left wall while building these rows: if w is its current value and R the current even half-gap row, the next odd value is |w−2R[0]|. The first value is 1; after the binary row is reached at depth 94 the odd value is again 1 and stays so. This is an audit of the given finite input, not an infinite prime argument.

```js
const X=1000000,S=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++) if(!S[p]){
 if(p>2)P.push(p);
 for(let j=p*p;j<=X;j+=p)S[j]=1;
}
const k=P.indexOf(312197),hits=[];
let V=Uint16Array.from({length:P.length-1},(_,j)=>(P[j+1]-P[j])/2);
let d=0,w=1;
for(;;){
 for(let t=0;t<=d;t++){
  const x=V[k+t-d-1];
  if(x>1) hits.push([t,d,x]);
 }
 if(!V.some(x=>x>1))break;
 w=Math.abs(w-2*V[0]);
 const W=new Uint16Array(V.length-1);
 for(let j=0;j<W.length;j++)W[j]=Math.abs(V[j+1]-V[j]);
 V=W;d++;
}
const last=Math.max(...hits.map(x=>x[0]));
const last4=Math.max(...hits.filter(x=>x[2]>4).map(x=>x[0]));
const initialMax=Math.max(...hits.filter(x=>x[0]===0).map(x=>x[2]));
if(k!==26961||d!==94||w!==1||initialMax!==18||last!==37||last4!==32||
 JSON.stringify(hits.filter(x=>x[0]===37))!=='[[37,37,2]]'||
 P[k+33]!==312551||P[k+38]!==312589)throw Error('row audit');
```

[Same-address transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) distinguishes the moving boundary from the literal depth. [Exact versus partial reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes an actual incoming vector from a uniform cap guarantee. [Shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) use one binary row to certify all deeper cells at once. The 38 is an exact finite time for this entrance and this continuation, not a uniform bound for prime-2 cooling.
