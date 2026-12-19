# Rule 30: exactly 21 right sites are needed to kill the constant gap-three stream

With an alternating center 0,1,0,1,…, sample the first right bit at the zero-center ticks. A gap of length 3 is three zeros between two sampled ones. In the free-boundary right model:

- **20** enforced sites admit a constant gap-three stream forever. A width-20 periodic strip can do so with temporal period **16** ticks, and cannot do so with period 8.
- **21** enforced sites forbid **eight consecutive** gaps of length 3, even with site 22 arbitrary at every tick. Exactly seven such gaps are realizable as a finite sequence.
- Thus no whole-line Rule 30 spacetime, **periodic or not on its right half**, has an alternating center with a constant gap-three stream. This strengthens [Euler's torus-only exclusion](https://github.com/eliottcassidy2000/math/blob/b9c2c2391988ad7d57034fda66ac2d172e93a5ef/research/rule30-periodic-center-mask-exact-lifting-and-gap-three.md). It does not rule out an alternating singleton center with a nonconstant gap stream.

The width threshold is sharp by projection: the width-20 witness works at every smaller width. The time span of the forbidden eight consecutive gaps is 64 actual ticks from the first mark to the ninth.

## Exact set transfer

Store the w right-site bits as an integer, site 1 least significant. At one tick with center bit c and free next boundary bit e the synchronous right strip updates by

    F(s,c,e)=(((s<<1)|c) XOR (s OR ((s>>1)|(e<<(w−1))))) mod 2^w.

The two-tick map uses center bits 0 then 1 and the four choices of the two boundary values. The operator T_b first filters for retained sample b at the current zero-center tick, then propagates by these two ticks. After the first sampled one take all states in T_1(U), where U is the whole strip's configuration space. One length-three gap thereafter is T_0 T_0 T_0 T_1 in time order.

Full counts immediately after successive marked samples are:

| Width | First mark and subsequent length-three gaps |
|---|---|
|20|172004, 19016, 5584, 2267, 1269, 659, 637, 637|
|21|334182, 33279, 9019, 3347, 1632, 697, 509, 272, **0**|

At width 20 the last equal cardinalities represent the identical 637-state subset, checked by sorted exact equality, not inferred from count alone. Draw a directed edge among those states for each possible whole-gap transition. An exact search finds no self-loop, and finds a two-step cycle with integer states **504084** and **834756**. These are states just after the sampled mark's two-tick propagation. Each whole-gap transition is eight real ticks, so the cycle realizes the claimed period. Any time-periodic strip realizing the marked stream must have period a multiple of eight and, when seen after many gaps, visit this fixed subset. The absence of a loop therefore proves the period lower bound. At width 21 the seventh nonempty subset and the empty eighth certify the exact finite horizon.

This gives a new forbidden word in the [alternating-center gap language](https://github.com/eliottcassidy2000/math/blob/e32f59574db152ea971a510809312f238f9e3bd5/research/rule30-period-two-six-column-gap-language.md), rather than only a smaller exponential growth bound. Constant gaps 1 and 4 still attain the density endpoints via [whole-line periodic solutions](https://github.com/eliottcassidy2000/math/blob/ce592d8eab4a7f04c531b7b0e99f4c437f34ac84/research/rule30-sparse-one-period-exclusions-and-alternating-density-tori.md), so the new information controls ordering, not the endpoint densities.

Archive lenses: [Rule 150 last birth times](https://github.com/eliottcassidy2000/math/blob/663ad941b6a6e4c77231fd216c3d86a4fe50c3b7/research/rule150-birth-time-moments-near-dyadic-widths.md) distinguish a finite onset bound from an eventual invariant; [the exact Gilbreath backup graph](https://github.com/eliottcassidy2000/math/blob/fc0c8fafa933c277a6829be7592717bfb9517bbd/research/gilbreath-three-backup-cuts-protect-the-noisy-pivot.md) keeps actual co-realizable trajectories rather than only marginal possibilities; [the torus inverse](https://github.com/eliottcassidy2000/math/blob/ce592d8eab4a7f04c531b7b0e99f4c437f34ac84/research/rule30-sparse-one-period-exclusions-and-alternating-density-tori.md) separates a folded time-periodic example from an unrestricted infinite right half.

## Node replay

~~~js

function gapThree(w){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Int32Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  stamp++;let n=0;
  for(let i=0;i<S.length;i++){
   const s=S[i];if((s&1)!==b)continue;const x=F(s,0,0),y=F(s,0,1);
   for(const z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)])if(marks[z]!==stamp){marks[z]=stamp;buf[n++]=z;}
  }
  return buf.slice(0,n).sort();
 }
 const least=step(Uint32Array.from({length:N},(_,i)=>i),1);
 function G(S){return step(step(step(step(S,0),0),0),1);}
 const all=[least],sizes=[least.length];let repeat=-1;
 for(let j=1;j<200;j++){
  const a=G(all.at(-1));sizes.push(a.length);
  if(!a.length)return {w,sizes,empty:j,repeat};
  const i=all.findIndex(x=>x.length===a.length&&a.every((t,k)=>t===x[k]));
  if(i>=0){repeat=i;return {w,sizes,empty:null,repeat,period:j-i,cycle:[...a]};}
  all.push(a);
 }
 return {w,sizes};
}

function minimumCycle(w,V){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M, ix=new Map(V.map((x,i)=>[x,i]));
 function step(S,b){let out=new Set();for(const s of S)if((s&1)===b)for(let k=0;k<4;k++)out.add(F(F(s,0,k&1),1,k>>1));return [...out];}
 const E=V.map(u=>step(step(step(step([u],0),0),0),1).map(v=>ix.get(v)).filter(i=>i!==undefined));
 let best=Infinity,order=[];
 for(let a=0;a<V.length;a++){
  let Q=[a],p=new Map([[a,-1]]),d=new Map([[a,0]]);
  for(let j=0;j<Q.length;j++){let u=Q[j],h=d.get(u)+1;if(h>=best)continue;
   for(const v of E[u]){
    if(v===a){best=h;order=[V[u]];for(let x=p.get(u);x!==-1;x=p.get(x))order.push(V[x]);order.reverse();break;}
    if(!p.has(v)){p.set(v,u);d.set(v,h);Q.push(v);}
   }
  }
 }
 return {best,order,edges:E.reduce((s,a)=>s+a.length,0)};
}

const a=gapThree(20),b=gapThree(21),cyc=minimumCycle(20,a.cycle);
if(JSON.stringify(a.sizes)!=="[172004,19016,5584,2267,1269,659,637,637]"||
   a.repeat!==6||a.period!==1||
   JSON.stringify(b.sizes)!=="[334182,33279,9019,3347,1632,697,509,272,0]"||
   b.empty!==8||cyc.best!==2||JSON.stringify(cyc.order)!=="[504084,834756]")
 throw Error("gap-three frontier");
console.log({width20:a.sizes,width21:b.sizes,cycle:cyc});
~~~
