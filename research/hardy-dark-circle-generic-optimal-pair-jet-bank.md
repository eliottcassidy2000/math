# A cycle of n pair jets is generically optimal for n dark marks

Use the [pair-jet reconstruction](https://github.com/eliottcassidy2000/math/blob/07a1fe2d3855f98964bc68638abd768f9602c4a5/research/tournament-clock-second-jet-recovers-marked-energy-circle.md): at a locked band edge, normalization by the singleton jets turns each named pair jet into an exact shorter-arc distance on the circle of total mode energy. The anchor-first worst-case comparison uses up to 2n−3 reads. Allow arbitrary pair banks instead.

**Generic characterization.** For n≥3, a fixed pair graph determines the labeled normalized circle, up to rotation and global reflection, for generic placements if and only if the graph is 2-vertex-connected. Hence exactly **n pair reads** are generically necessary and sufficient, even compared with adaptive strategies: use any fixed Hamiltonian cycle *of the query labels*, without knowing their physical order. Generic excludes a finite union of resonance hyperplanes, as well as coincidences and antipodes. It is not a worst-case guarantee.

## Closing the sign constraints

Represent the true circle positions by x_i modulo 1. For every queried edge, an alternative placement must use either the same directed displacement modulo 1 or its negative; call that sign σ_e. For each simple queried cycle orient all its edges consecutively. The alternative closure then gives Σ_e σ_e (x_head−x_tail)∈Z. Its coefficients on the true coordinates are in {−2,0,2}. Off the finitely many nonzero resonance hyperplanes they must all be zero, so the signs are the same around the entire cycle.

In a 2-vertex-connected graph, any two edges with common vertex v belong to one simple cycle: join their other ends by a simple path in the graph with v deleted. Thus signs agree at each vertex and, by connectivity, globally. The alternative is just a common rotation or reflection.

A disconnected query graph allows rotation of a component. At a cut vertex, reflect just one component of the deleted graph around the cut vertex. This preserves all queried distances and, generically, produces neither a coincidence nor a global isometry. These operations apply on an individual adaptive transcript too: the alternative sees all the same queried replies. A graph on n labels with fewer than n distinct pairs cannot be 2-vertex-connected, which gives the generic lower bound. The cycle upper bound does not eliminate bad resonances: for positive unequal a,b with a+b<1/2, the labeled positions (0,a,a+b,b) and (0,a,a−b,−b) share the four cycle-edge reads (a,b,a,b) but are not congruent.

## The abstract circles occur in positive physical clocks

Fix any desired positive normalized gap weights w_i on n marks. Choose a common E so that Ew_i>4 for every i, and put β_i=1−sqrt(Ew_i/2−1)<0. Use a physical gap of length four for each arc. At λ=1 take the locked wave inside gap i, including both endpoints, as
```
(0,A_i,β_i A_i,A_i,0),      A_i=(-1)^i.
```
Its three internal recurrence coefficients are β_i,2/β_i,β_i, so all masses, given by two minus these coefficients, are positive. At every zero, the amplitudes on its two sides cancel; its mass may be any positive number. The resulting period-4n wave has multiplier (−1)^n, and the gap energy is 4−4β_i+2β_i²=Ew_i. The first jets are all identical up to their common specified sign, because every A_i²=1 and the total E is prescribed. Two alternative circles can be built at the same E by choosing it large enough for both. A uniquely largest mass at one zero can force the mass word to have least period 4n without changing these data.

This realizes the exact distance geometry in genuine positive clocks; it does not identify the hidden masses from the pair bank or address the worst-case budget for unrestricted pairs.

## Replay

Checks 800 generic label cycles with exact modular distances, and 950 reflected-gap constructions with rational recurrence coefficients.

```js
let checks=0,seed=81247;
const rnd=N=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>8)%N;};
const Q=1000000007;
for(let n=3;n<=10;n++)for(let s=0;s<100;s++){
 const x=[0,...Array.from({length:n-1},()=>rnd(Q))];
 const D=x.map((a,j)=>{let b=(x[(j+1)%n]-a+Q)%Q;return Math.min(b,Q-b);});
 let closes=0;
 for(let m=0;m<1<<n;m++){
   let v=0;for(let j=0;j<n;j++)v+=(m>>j&1?1:-1)*D[j];
   if(v%Q===0)closes++;
 }
 if(closes!==2)throw Error([n,x,D,closes]);checks++;
}
for(let n=2;n<=20;n++)for(let k=0;k<50;k++){
 const profile=[],w=[];
 for(let j=0;j<n;j++){
  const b=-(1+rnd(100)),a=j%2?-1:1;
  profile.push([0,1,0],[a,1,b],[a*b,b,2],[a,1,b]);
  w.push(2+2*(b-1)**2);
 }
 for(let s=0;s<4*n;s++){
   const [a,d,c]=profile[s],z=s?profile[s-1][0]:-1, x=s+1<4*n?profile[s+1][0]:0;
   if(d*(x+z)!==c*a)throw Error("locked recurrence");
 }
 for(let j=0;j<n;j++){
  const b=profile[4*j+1][2];
  if(2*(2-b)+(2*b-2)*b!==w[j])throw Error("energy");
 }
 checks++;
}
console.log(checks);
```
