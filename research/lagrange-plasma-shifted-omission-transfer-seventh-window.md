# A shifted omitted-edge transfer narrows Plasma's seventh-leader window

Using [the source omission certificate](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/two_largest_classes.tex#L307-L430) and [Heraclitus's exact sixth-leader rows](https://github.com/eliottcassidy2000/each-problem/commit/1861a16d884b83f98482344a2597848834ad371e), for every n≥83 the seventh largest class belongs to the x_(n−h) family with h≥18. In particular h=7,…,17 are not seventh. The winner within the remaining window is not claimed.

## Keep the shift across the first omitted edge

Use the source's tree (y,k,e), retained cap E=34,K=64, and R(h,r)=Σ_(k(y)≤r,y>3) 2^(−e(y)) D_h(2^(e(y)−1)−y). From a retained parent y with k<K and 3 not dividing y, let the first omitted gap be g₀≥q+1, q=E−e+1, followed by j more gaps. For fixed j and k+j+1≤K, the entire contribution to R is exactly

    2^(−E−1) D_(h+j+1)(−2^(E−e+1)y + 3^(j+1) 2^(E−j−1)).

To prove this, write the inverse map as Φ_g(x)=(2^g x−1)/3. Starting at −y, the j+1 steps give −y'. If the initial site is instead −y+3^(j+1)2^(e−j−2), all the original first j+1 integrality conditions are unchanged: the interim difference is divisible by the remaining power of 3 in the ring of dyadic rationals. The final difference is exactly 2^(e'−1), giving the argument of D_h. Replace g₀ by g₀−q≥1 and multiply the starting site by 2^q; all resulting arguments and gates are unchanged while the prefactor becomes 2^(−E−1). Then apply the gap-transfer identity j+1 times. The root's forbidden g=1 does not affect omitted loops, since its first omitted gap is already larger.

This differs from the unshifted C_h omission calculation. The correction term is 0 modulo 3^L once j≥L−1, so a size-L prefix table requires at most L separate addresses per parent, independent of K. The count of late repeated addresses is exact because the parent depth bounds the remaining j. Dropping the k+j+1≤r restriction gives a uniform upper bound. Depth>K adds only Uτ, using the source bound τ<.00000013.

## Certified numerical gains and ranking

For h≥L, use D_(h+j+1)(z)≤U D_L(z). The 49-bit downward prefix table below gives the exact weighted sums before U and row-error correction:

| prefix L | numerator over 2^84 | upper bound for the entire omitted R when h≥L |
|---:|---:|---:|
|12|103948044355382846796|.000008054|
|16|20540913610571436417|.000001745|

It visits 325070 eligible retained parents with a total multiplicity of 15939105 after repeating late addresses. For the prefix table use the source error bound 3(2^L−1)/2^49; the 65 initial updates make it applicable with this fixed-point scale. Multiply by the multiplicity and 2^(−E−1), then add Uτ, to verify both bounds by rational comparison. Every table entry in the replay is an exactly represented integer smaller than 2^53; the summed values are BigInts. A separate finite direct check on 792 small parent/position examples summed gaps up to 28 plus the first-gap shift and matched the address shift to within 8·10^(−10) before including the geometric tails.

In Heraclitus's B_h comparison, the retained R summands have mass W−5/4, not W, since the root and y=3 were already evaluated separately. Thus their 30-bit row error plus the mode error costs only (W−1/2)e_h/2^30. Use the old omitted bound for h≤11, the L=12 bound for 12≤h≤15, and the L=16 bound for h=16,17. The maximum upper bound across h=7,…,17 is <1.096667585. The lower row at h=19 is >1.096668282 and is available when n≥83. Therefore all those low h, as well as h=1 and all nonfamily rows, lose to a non-top-six candidate. The seventh-place window is h≥18. We have not yet controlled the comparison between h=18,19 and the infinite remainder.

```js
for (const depth of [12,16]) console.log((function(){
const L=depth,E=34,K=64,S=2**49;let prev=[S];
for(let h=1;h<=L;h++){const m=3**h,d=new Float64Array(m);let p=0,x=1;for(let i=0;i<65+2*3**(h-1);i++){p=Math.floor(p/2)+(x%3===1?prev[(x-1)/3]:0);x=(x+(x%2)*m)/2;d[x]=p}prev=d}
const M=3**L,at=z=>BigInt(prev[((z%M)+M)%M]),shift=Array.from({length:L-1},(_,j)=>3**(j+1)*2**(E-j-1));
let cnt=0,multiplicity=0,sum=0n,st=[[1,0,0]];
while(st.length){const [y,k,e]=st.pop();if(k<K&&y%3){cnt++;const base=-(2**(E-e+1))*y;const allowed=K-k;multiplicity+=allowed;
 for(let j=0;j<Math.min(allowed,L-1);j++)sum+=at(base+shift[j]);
 if(allowed>=L)sum+=BigInt(allowed-(L-1))*at(base);
 for(let g=y===1?3:y%3;g<=E-e+1;g+=2)st.push([(2**g*y+1)/3,k+1,e+g-1]);
}}
return {cnt,multiplicity,sum:String(sum),approx:Number(sum)/2**84, upper:1.463*(Number(sum)/2**84+0.00000013)}
})());
```

## Archive splices

* [Signed subset-sum reliability](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-alphabet-subset-scalar-johnson-layer-reliability.md): knowing the total does not fix how the mass aligns with named cuts. Here the omitted tree weight needs its shifted endpoint to control the actual remainder.
* [Antiperiodic digit pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antiperiodic-digit-pairing-and-merged-wheel-holes.md): a projection can kill a whole modular correction in high digits while preserving an exact low-digit register. Here the shift vanishes modulo 3^L precisely once j+1≥L.
* [Complement-class Gram charges](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): the large universal charge can be replaced by the actual overlap for most rows. Here the old UΔ bound ignores the shift and is far larger than the shifted-prefix bound.

All claims concern normalized inverse-gap mass, not actual positive Collatz convergence.
