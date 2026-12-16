# A sparse-defect replay of the four-million Gilbreath wall

The earlier [four overlapping cap-two shelves](https://github.com/eliottcassidy2000/math/blob/64a9b5d4d22e60cd01fe73b757c0d47f342b7932/research/gilbreath-anchored-wall-four-overlapping-cap-two-certificates.md) certify the wall through prime 3,999,971. Their final shelf uses the complete cap-two row at depth 124 of the odd-prime half-gaps. To build the same certificate one need not compute all integer folds through depth 124. A full scan through depth **40**, then only cones touching its **1,899** entries above two, works. This saves about **60% of the adjacent absolute differences** (14,057,205 instead of 35,102,106). It also uses 107,269 closed-form boundary queries and 1,064,126 Pascal taps; the percentage is not an elapsed-runtime claim.

## Two exact interfaces

Use a snapshot w after d full rounds and flag the set B={i:w_i>2}. For any later cell (j,t), the original snapshot cone is the interval [j,j+t]. Mark that cell dirty exactly when this interval intersects B. Dirty positions in layer t are the union of clipped intervals [i−t,i] for i∈B. For a clean cell there are two cases, using the [exact maximum-cone mask theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md):
- If its snapshot cone contains an odd entry, the value is binary, and its value is the XOR of the parity bits at the Pascal taps i⊆₂t.
- Otherwise its snapshot entries are 0 or 2; take twice the XOR of the bits w_i/2 at the same taps.

Prefix sums decide cleanliness and the existence of an odd entry. Thus each dirty cell can use its stored dirty parents and obtain its clean parents directly from the snapshot, without filling any intervening clean cells. Induction proves the resulting values are exact. In particular all unvisited output cells are known to be ≤2. The algorithm is not assuming that dirty cells themselves stay higher than two.

At depth 124 the dirty cells all pass the cap, and the leftmost value is 1. Those are exactly the facts the final shelf requires. At depths 0, 7 and 28 the three earlier cap-two shelves are checked during the full scan. Their intervals [0,6], [7,28], [28,1828] overlap the final interval [124,283143] and cover the finite normalized wall. The argument does not bound the future defect density of the consecutive-prime tape; it gives a sparse exact replay for this finite prefix.

The cross-thread mechanism is the same as the [signed Collatz interior-table comparison](https://github.com/eliottcassidy2000/math/blob/4fbef2bb3ea116af005be14208259e85853608bc/research/collatz-swapped-hops-same-endpoint-first-literal-witness.md): keep a named interior read exactly where a simple shared projection stops determining the state. Here the cut is at a cone hit by a snapshot defect, and the replacement oracle is Pascal parity plus the maximum-mask gate.

## Standalone JavaScript replay

```js
function replay(){
const limit=4_000_000,S=new Uint8Array(limit+1),p=[];
for(let x=2;x<=limit;x++)if(!S[x]){if(x>2)p.push(x);if(x*x<=limit)for(let j=x*x;j<=limit;j+=x)S[j]=1;}
let w=Int32Array.from(p.slice(1),(x,j)=>(x-p[j])/2),N=w.length,full=0,integer=0,closed=0,taps=0,first=[];
for(let d=0;d<=40;d++){
 let k=0;while(k<w.length&&w[k]<=2)k++;if(w[0]===1)first.push([d,d+k-1]);
 if(d<40){for(let j=0;j<w.length-1;j++){w[j]=Math.abs(w[j+1]-w[j]);full++;} w=w.subarray(0,-1);}
}
const odd=new Int32Array(w.length+1),bad=new Int32Array(w.length+1),sites=[];
for(let j=0;j<w.length;j++){odd[j+1]=odd[j]+(w[j]&1);bad[j+1]=bad[j]+(w[j]>2);if(w[j]>2)sites.push(j);}
const dirty=(j,t)=>bad[j+t+1]>bad[j];
function clean(j,t){
 if(dirty(j,t))throw Error("uncertified cone");
 closed++;const hasOdd=odd[j+t+1]>odd[j];let z=0;
 for(let q=t;;q=(q-1)&t){z^=hasOdd?w[j+q]&1:w[j+q]>>1;taps++;if(q===0)break;}
 return hasOdd?z:2*z;
}
let prev=w,cur=new Int32Array(w.length);
for(let t=1;t<=84;t++){
 const u=w.length-t,ranges=[];
 for(const j of sites){const l=Math.max(j-t,0),h=Math.min(j,u-1);if(l>h)continue;const r=ranges.at(-1);if(r&&l<=r[1]+1)r[1]=h;else ranges.push([l,h]);}
 for(const [l,h] of ranges)for(let j=l;j<=h;j++){
  const a=dirty(j,t-1)?prev[j]:clean(j,t-1),b=dirty(j+1,t-1)?prev[j+1]:clean(j+1,t-1);
  cur[j]=Math.abs(a-b);integer++;if(t===84&&cur[j]>2)throw Error("not capped");
 }
 if(t===1)prev=new Int32Array(w.length);
 [cur,prev]=[prev,cur];
}
const wall=dirty(0,84)?prev[0]:clean(0,84);
if(wall!==1)throw Error("no anchor at 124");
for(const [a,b]of [[0,6],[7,28],[28,1828]])if(!first.some(([x,y])=>x===a&&y>=b))throw Error("early shelf");
return {N,sites:sites.length,full,integer,closed,taps,wall,verifiedDepth:[0,N-1]};
}
console.log(replay());
```
