# Every additional spare Rule 126 read sits on the same minimax plateau

The [one-spare result](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md) optimizes the local weighted envelope for the three-parameter limiting law. Its constant does not improve with *any further finite number of spare reads*, at any fixed outlier budget e≥1. We give a finite classification of all banks for the limiting fixed-offset objective, without claiming uniform finite-depth optimality when offsets grow with N.

Write r=ρ/θ with 1.63203<r<1.63205. A bank B has m distinct nonnegative offsets, with deepest offset 0, and q=m−2e≥4. As in the source, its limiting objective is

    max over q-sets S⊂B { min over triples T⊂S G(T) },
    G(a,b,c) = sum over i∈{a,b,c} of r^i / product_{j≠i}|i−j|.

Put C=G(2,3,8) (about 2.99107). The optimum for **every q≥4** is r^(2e−2) C. For e=1 the optimum banks are determined as follows. Keep the part of the bank in [0,12], called its core. A core on i offsets has the same objective with q=i−2. The optimum core counts for i=6,…,13 are
     
    6, 27, 56, 70, 56, 28, 8, 1.

Equivalently, **an optimal bank is any superset of one of the six original one-spare winners**. The replay verifies this directly on the core; adding a read cannot increase the objective because each new shared set contains an old shared set of one fewer points. The remote-offset test below then gives the same characterization for unbounded offsets. After choosing an optimal core, append any distinct offsets ≥13 to reach the desired bank size. If the maximum allowed offset is M≥12, the resulting exact count for e=1 is the sum over i of the listed core count times binomial(M−12,m−i), with infeasible binomial coefficients zero. In closed form for M≥11 it is binomial(M−4,m−5) minus binomial(M−10,m−5): keep the five mandatory offsets {0,1,2,3,8}, and require at least one of the six optional seed offsets. For general e, prepend offsets 0 through 2e−3 to any e=1 optimum shifted up by 2e−2; these are all optima.

## Why an arbitrarily old read is inert on the plateau

Any triple containing a largest offset s≥13 costs at least r^s/s²>C; this follows at s=13 from the stated rational bracket and only increases thereafter. Partition q-sets by whether they contain the largest offset s. If the remaining bank has an offending (q−1)-set, append s: none of its new triples repairs the offense at threshold C. Conversely if every (q−1)-set in the remaining bank has a triple of cost ≤C, so does every q-set of the whole bank. The same argument works for strict inequality. At q=4 the remaining three-read overlap problem for e=1 is the [five-depth result](https://github.com/eliottcassidy2000/math/blob/72fbc363af5bffaa40b1e0b35e212af04ed04822/research/rule126-one-outlier-optimal-five-depth-bank.md), whose optimum exceeds C. Consequently we may strip remote offsets until we get a core with at least six points, or reject the bank if the strip would leave only five. The finite core calculation finds none below C and the stated number exactly at C. There is always some optimum for any m≥6, by starting with a six-offset winner and appending remote points.

## Prepending for all q

Removing the zero offset and translating the remaining offsets down by their minimum a≥1 lowers the cost by at least r^a in the lower-bound comparison at fixed q. Thus an optimal larger bank, if the optimum is exactly r times the prior one, must have a=1 and an optimal tail. For the converse, prepend zero to such a translated tail. For a new shared q-set containing zero, find its first missing offset. If there is a gap among 0,…,q−1, shift the initial occupied interval up by one and leave the rest alone. The resulting q-set lies in the tail. On any triple this shift weakly shrinks all pairwise distances and weakly increases all powers r^i, so the cost cannot decrease. Pull back a minimizing triple from the tail. If there is no gap, the shared q-set contains {0,1,3}, whose cost is already below rC, by the same rational bracket. This proves the prepend step at any overlap size q. Apply it 2e−2 times.

## Exact core replay

Use a hypergraph on [0,12]. Its edges are the triples with cost below C (respectively at most C). A q-set with no edge is exactly the obstruction. The replay propagates the edge-presence flags and the largest size of a set containing no edge through the subset lattice. There are 50 triples strictly below the threshold; the only equality is {2,3,8}. Every comparison other than this named equality is strict throughout the rational bracket.

```js
const L=163203n,U=163205n,B=100000n,n=13;
function z(a,b,c,r){a=BigInt(a);b=BigInt(b);c=BigInt(c);const x=b-a,y=c-b,t=c-a;return [x*r**c+t*r**b*B**(c-b)+y*r**a*B**(c-a),x*y*t*B**c];}
const gt=([a,b],[c,d])=>a*d>b*c,low=z(2,3,8,L),up=z(2,3,8,U);
const Lt=new Uint8Array(1<<n),Le=new Uint8Array(1<<n);
const qual=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){const t=(1<<a)+(1<<b)+(1<<c);
 if(gt(low,z(a,b,c,U))){Lt[t]=Le[t]=1;qual.push([a,b,c]);}
 else if(a===2&&b===3&&c===8)Le[t]=1;
 else if(!gt(z(a,b,c,L),up))throw Error([a,b,c]);
}
const pc=new Uint8Array(1<<n),I=new Uint8Array(1<<n),J=new Uint8Array(1<<n),counts=Array.from({length:n+1},()=>[0,0,0]),W=[];
for(let s=1;s<1<<n;s++){
 pc[s]=pc[s>>1]+(s&1);
 for(let b=s;b;b&=b-1){const u=s^(b&-b);Lt[s]|=Lt[u];Le[s]|=Le[u];I[s]=Math.max(I[s],I[u]);J[s]=Math.max(J[s],J[u]);}
 if(!Lt[s])I[s]=pc[s];if(!Le[s])J[s]=pc[s];
 const k=pc[s]-2;if(s&1&&k>=4){if(I[s]<k)counts[pc[s]][0]++;else if(J[s]<k){counts[pc[s]][1]++;W.push(s);}else counts[pc[s]][2]++;}
}

if(counts.slice(6).map(x=>x.join(":")).join(",")!=="0:6:786,0:27:897,0:56:736,0:70:425,0:56:164,0:28:38,0:8:4,0:1:0") throw Error("core counts");
const seeds=W.filter(s=>pc[s]===6);
if(W.some(s=>!seeds.some(seed=>(s&seed)===seed)))throw Error("no one-spare seed");
console.log(counts);
```

This is the local adversarial envelope for this particular Rule 126 observation problem. It is not an assertion about actual errors in the orbit, Rule 30, or prime gaps.
