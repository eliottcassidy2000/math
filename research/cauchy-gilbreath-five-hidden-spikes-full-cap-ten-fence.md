# Five hidden spikes reach the full cap-ten length fence

[Hadamard's three-source witness](https://github.com/eliottcassidy2000/math/blob/cd99276cb2b9d869407232088f2a0b189f8e6f1a/research/hadamard-gilbreath-sharp-hidden-two-and-three-spike-depths.md) and [Euclid's concurrent four-source witness](https://github.com/eliottcassidy2000/math/blob/542caeeff96a3500e3adaebff7843a080f6bba83/research/euclid-gilbreath-four-hidden-spikes-at-full-length.md) extend to an exact **five-way** effect at depth **448**. The half-gap arms are six identical copies of Shannon's 74-gap arm W. The five marked joining spacings, measured between the starts of successive arms in half-gap units, are
```
H * (120,361,146,193,157).
```
All 31 proper subsets of those scale-dependent spacings have **zero apex slope**, while all five together give apex exactly
```
2H + 25925612256112139213820699
```
for H at least 16024175945926861155113035 in the admissible progression. The thresholds here are sufficient for the claimed affine branches, not proved minimum. Each inactive spacing is held fixed at any sufficiently large admissible multiple, not removed from the list of raw gaps.

**Sharpness in depth.** [Shannon's all-wheel cap-ten fence](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md) gives at most 74 ordinary small gaps per bounded arm. At most five exceptional gaps therefore give at most 6*74+5=449 raw gaps, depth 448. The full length is realized in the wheel-admissible model here. In particular, checking all joint interactions of order at most four can miss an unbounded apex **at the largest possible depth**, even on positive integer gap words.

**Arithmetic and replay.** Choose H to be a sufficiently large multiple of the product of odd primes up through 449. Every arm-start shift is then zero at each such prime (also for inactive spacings chosen from the same multiples). All its prime-offset residues belong to the one arm's admissible residue set, and primes larger than 450 cannot be filled by 450 marked points. The prime 2 is automatic in ordinary units. The actual joining half-gap is the starting-point spacing less the preceding arm's half-span, so every join is positive and exceptional. Evaluate the difference triangle on affine pairs (slope,intercept), with lexicographic sign. A zero slope tie is resolved by the intercept and cannot change any slope; hence the proper-subset test needs no particular fixed finite joining constants. The final threshold covers every nonzero-slope sign comparison. As an independent four-way check two additional directions are also included in the replay.

**Actual-prime obstruction, not a realization.** Every full-length five-spike window would begin with the 224-gap saturated two-spike window (three maximal 74-gap arms). The [sharp actual-prime two-spike height exclusion](https://github.com/eliottcassidy2000/math/blob/6b708fb63c7fadb2865ad36f3d635b0056988ab1/research/heraclitus-gilbreath-saturated-two-spike-wheel-height.md) therefore excludes the five-spike full fence on consecutive primes starting at or below 1.99×10^23. No shorter window, actual realization above that limit, or leading wall claim follows.

Three historical transfers: [unramified Frobenius hidden circuits](https://github.com/eliottcassidy2000/math/commit/0c12a1ba88873d0baa4e7052ee5a2235dd15bc99) separate every proper marginal from the full joint signal; [the Hamiltonian full-XOR replay](https://github.com/eliottcassidy2000/math/commit/02f635b9de547520965945cbdafe2a5f3f632416) supplies a contrasting parity-only invisibility model; [integer wake decimation](https://github.com/eliottcassidy2000/math/commit/56ff2b0b38ad23838a76d0b009e11951505165ca) marks actual magnitudes rather than interpolating from one impulse. Here all proper-subset tests concern one fixed positive direction, not zero behavior for every choice of a proper subset's weights.

```js
const W=[..."32432123454234512435343533421215151354323342454321245334353454515121231321"].map(Number);
function run(sizes,X){
 let a=[];for(let i=0;i<sizes.length;i++){const D=W.slice(0,sizes[i]);for(const g of D)a.push([0,BigInt(g)]);if(i<X.length)a.push([X[i],-BigInt(D.reduce((r,g)=>r+g,0))]);}
 let H=0n;while(a.length>1)a=a.slice(1).map(([s,b],i)=>{const [t,c]=a[i],u=s-t,v=b-c;if(u){const h=(v<0n?-v:v)/BigInt(Math.abs(u));if(h>H)H=h;}return u<0||u===0&&v<0n?[-u,-v]:[u,v];});
 return [a[0][0],String(a[0][1]),String(H+1n)];
}

const facts=[[4,[7,69,6,326]],[4,[409,325,341,357]],[5,[120,361,146,193,157]]];
let res=[];
for(const [k,V] of facts){
 const sizes=Array(k+1).fill(74),full=run(sizes,V);
 for(let m=0;m<2**k-1;m++)if(run(sizes,V.map((z,i)=>m>>i&1?z:0))[0]!==0)throw Error([k,m]);
 if(full[0]!==2)throw Error(full);
 res.push({k,V,full});
}
if(JSON.stringify(res.at(-1).full)!==JSON.stringify([2,"25925612256112139213820699","16024175945926861155113035"]))throw Error("five-way value");
const S=[0];for(const g of W)S.push(S.at(-1)+g);
const isp=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
for(let p=3;p<=449;p+=2)if(isp(p)&&new Set(S.map(x=>x%p)).size===p)throw Error("wheel");
console.log(res);
```
