# Six half-allocations sharply guarantee the Pollock split-center boundary at 27

Use equal-parity integers x,y and the shifted index packet (a+x,a−x,3a+y,3a−y). The shell is Q=x²+3y²; at **Q=27a²**, a is even. Write
```
D(a)=∏_(p≡1 mod 3) (v_p(a)+1).
```
If **D(a)≥6**, this shell has a packet with **four distinct nonzero tetrahedral terms** and the same first and third moments, hence the same exact tetrahedral and octahedral targets in the inherited transport. The integer threshold is sharp as a sufficient condition using only D(a): at **a=2·67⁴**, D(a)=5 and none of the shell's integral packets is strictly positive. Even two different split primes are not enough by themselves: a=2·13·19 also fails. This is a chart theorem, not coverage of every integer in either Pollock conjecture.

This addresses the endpoint left by the [49/91 positivity result](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md), in a different direction than [using a deep power of 7 for density of angles below 28](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md). Here the target is exactly 27, and any qualifying split factors work without computing their angles.

## Pigeonhole on the half-bank

Write u=√−3 and z=(x+yu)/2 in the Eisenstein integer ring. The baseline z₀=3a u/2 is vertical and integral. For each split rational prime p, choose one of its prime factors π_p. Multiplication by g_p=π_p/conjugate(π_p) preserves norm and transfers one copy of its conjugate prime factor. In z₀ there are exactly v_p(a) copies in each direction, so all signed allocations t_p with |t_p|≤v_p(a) are allowed.

First take only half of each range, t_p in [0,v_p(a)]. The D(a) rotations ∏g_p^t_p are distinct modulo the six units: if two differed by a unit, comparison of valuations at each nonassociate π_p and its conjugate forces their exponents to agree. On the 60° angle circle, if D(a)≥6, two of these rotations differ in angle, modulo units, by δ with 0<δ≤10°. Crucially, the *difference* of the two half-bank labels still lies in the legal signed bank. Thus a genuine same-parity representation of the shell lies at nonzero angle δ from vertical after a unit rotation and possibly a reflection.

Now |x|=√27 a sin δ < (10/11)a, using π<22/7, sin δ≤δ, and 27(11/63)²<(10/11)². Also 0<|y|=3a cos δ<3a. Here a≥2·7³ since D(a)≥6 forces at least three split-prime factors counted with multiplicity. Hence a−|x|≥2. If |y|=3a−1, the norm equation would give x²=18a−3, impossible modulo 9. Therefore 3a−|y|≥2 as well. This proves all shifted indices are ≥2, not merely positive (index 1 gives a zero tetrahedral term).

Both within-pair differences are nonzero. After choosing x,y>0, a cross-pair equality could only have y=2a±x. Substituting into the shell gives 4(x/a)²±12(x/a)−15=0 with irrational roots, impossible. The four terms are distinct. The invariant sums remain 8a and 56a³+6aQ.

## Exact counterexamples

At a=2p^v the Eisenstein norm Q/4 is 27p^(2v), so unique factorization gives exactly the rotations of z₀ by g_p^j for −v≤j≤v, up to units. There are no new directions from the ramified prime 3. At a=2pq the same argument gives the full product of the two signed one-step choices. The integer replay lists all these representations for the two counterexamples. It also checks examples at a=2·67⁵ and a=2·7²·13. The latter already realizes (|x|,|y|)=(693,3801) and (1197,3759) at a=1274.

A useful structural difference from [the 4a² boundary](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md) is that counting full unit orbits alone does not target an open arc: here the counted half-bank has a legal difference operation. This is the same distinction as the [tagged divisor-shore atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) between counting valuations and preserving where each can move. The [Pythagorean orientation phase diagram](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-pollock-pythagorean-hexagonal-orientation-phase-diagram.md) supplies a separate reason to keep the geometric admissibility interval rather than a scalar norm. Neither analogy is used as a Pollock representation proof outside the stated chart.

```js
function primes(B){return Array.from({length:B-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});}
function splitter(p){
 for(let y=1;3*y*y<4*p;y++){const x=Math.sqrt(4*p-3*y*y);if(Number.isInteger(x)&&x>0&&x%2===y%2)return [BigInt(x),BigInt(y)];}
 throw Error(p);
}
function probe(pe){
 const a=2n*pe.reduce((z,[p,v])=>z*BigInt(p)**BigInt(v),1n);
 let reps=[[0n,3n*a]];
 for(const [p,e] of pe){
  const pp=4n*BigInt(p),[x,y]=splitter(p),c=x*x-3n*y*y,d=2n*x*y, out=[];
  for(const [u,v] of reps)for(let j=-e;j<=e;j++){
   let [s,t]=[u,v];const z=j<0?-d:d;
   for(let k=0;k<Math.abs(j);k++){
    const n=c*s-3n*z*t,w=z*s+c*t;
    if(n%pp||w%pp)throw Error("nonintegral");
    [s,t]=[n/pp,w/pp];
   }out.push([s,t]);
  }reps=out;
 }
 const abs=x=>x<0n?-x:x, hits=new Set();
 for(let z of reps)for(let i=0;i<6;i++){
  const [x,y]=z;if(x*x+3n*y*y!==27n*a*a)throw Error("norm");
  if(abs(x)<a&&abs(y)<3n*a)hits.add([abs(x),abs(y)].join());
  if((x-y)%2n)throw Error("parity");z=[(x-3n*y)/2n,(x+y)/2n];
 }
 return {a:String(a),hits:[...hits]};
}
const data=[probe([[67,4]]),probe([[13,1],[19,1]]),probe([[67,5]]),probe([[7,2],[13,1]])];
const expect=[{a:"40302242",hits:[]},{a:"494",hits:[]},
 {a:"2700250214",hits:["529681275,8094976233"]},
 {a:"1274",hits:["693,3801","1197,3759"]}];
if(JSON.stringify(data)!==JSON.stringify(expect))throw Error("boundary witnesses");
console.log(data);

```
