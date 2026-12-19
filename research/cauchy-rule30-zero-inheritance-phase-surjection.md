# Independent late-phase control with every inherited report fixed at zero

The [mixed-difference obstruction](https://github.com/eliottcassidy2000/math/blob/974721f64e9c652e076e4daddd027ad36fdd5a5d/research/cauchy-rule30-phase-comb-late-part-no-linear-null.md) proves that the zero-inheritance fiber spans all phase directions, but span need not give actual simultaneous control. Here is a stronger finite construction: **on any set of nonconsecutive latest phase times, every prescribed vector is realized on the same zero-inheritance fiber**. In particular the full late-phase register has at least 2^ceil(M/2) distinct outputs at every dyadic cut N≥4 and phase count M<N. No assumption of arbitrary external additive sources is made.

Use an ambient, reflection-symmetric cut row supported on [−N,N] with center zero. Its inherited Rule 150 center trajectory vanishes at each time, by linearity and reflection, so all inherited dyadic phase reads from [Fermat's comb](https://github.com/eliottcassidy2000/math/blob/f9d3fb2732558e62624bb9de8b2d748da262b2e8/research/fermat-rule30-stationary-dyadic-phase-comb-rank.md) are zero. For each chosen phase, name its last time t in the block, so t∈[N−M,N−1]. Set both sites ±(t−1) to 1 and make the bit at ±t a free common variable. Fix all other sites to zero. A spacing of at least two between selected times ensures no free site is a fixed blocker for another query.

Changing the bit at ±t cannot affect any center entry before t. At time t, its left component at −t toggles the center independent of every other input, by the unique extreme-left path and left permutivity. Its right component at t has no effect at time t: the center bit at the first potential relay t−1 was fixed at 1, so Rule 30 there ignores the right input; the discrepancy's remaining distance is then too large. Thus the output of the named phase toggles when its own free bit toggles, for **every setting** of all other free bits. The outputs in earlier last-time phases are unchanged, and no later free bit influences the current phase. Choosing the free bits in increasing t is therefore a triangular bijection onto the selected phase vector. Taking every other time proves the cardinality bound. The claim includes arbitrary phase assignments for the selected subset, not all M phases at once.

The fixed blockers are analogous to the [cap-ten frontier's named checks](https://github.com/eliottcassidy2000/math/blob/697e3fe1f742dca8a8e9eed749e5e9954cd5a3ed/research/cauchy-gilbreath-noisy-span-bit-two-adaptive-checks.md) in that their locations, not just their count, matter. This is a causal analogue of the [ancient local-update obstruction](https://github.com/eliottcassidy2000/math/blob/c0d47b3f14b2b5a754b8feb4fea4c375edba344b/05-knowledge/results/incidence_attractors_20261028/THEORY.md): choosing actual allowed local witnesses is stronger than having the right dimension in a quotient. Here nothing says these symmetric cut rows arise from the single-impulse Rule 30 orbit.

```js
function output(N,M,ts,word){
 const o=2*N+2,L=4*N+5;
 let r=new Uint8Array(L),h=0;
 for(let i=0;i<ts.length;i++){
  const t=ts[i];r[o-t+1]=r[o+t-1]=1;r[o-t]=r[o+t]=(word>>i)&1;
 }
 for(let t=0;t<N;t++){
  const i=ts.findIndex(s=>s%M===t%M);
  if(i>=0)h^=r[o]<<i;
  const q=new Uint8Array(L);
  for(let j=1;j<L-1;j++)q[j]=r[j-1]^(r[j]|r[j+1]);
  r=q;
 }
 return h;
}
for(const N of [4,8,16,32])for(let M=1;M<N;M*=2){
 const ts=Array.from({length:Math.ceil(M/2)},(_,i)=>N-M+2*i);
 const im=new Set();for(let x=0;x<2**ts.length;x++)im.add(output(N,M,ts,x));
 if(im.size!==2**ts.length)throw Error([N,M]);
}
```
