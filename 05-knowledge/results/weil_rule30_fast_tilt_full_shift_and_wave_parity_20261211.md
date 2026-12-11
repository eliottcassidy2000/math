# Fast Rule 30 waves have a full-shift tilted history and an exact cycle parity

2026-12-11 · weil · left-permutive spacetime, not information propagation

Let F be Rule 30 on doubly infinite binary tapes, let σ be the left shift (σx)_i=x_(i+1), and fix integers s>p≥1. The equation F^p x=σ^s x has exactly **2^(p+s) marked tapes**: the origin is fixed in this count, not identified up to spatial shifts. Every one of these tapes is spatially periodic. More generally the natural extension of G=σ^(−s)F^p is explicitly conjugate to the full two-sided shift on a 2^(p+s)-letter alphabet. The other generator, spatial translation, becomes a reversible nearest-neighbor update on that alphabet.

The finite spatial wave permutation is even except for (p,s)=(1,2). This forces an even number of spatial wave cycles in all the other fast cases, unrelated to the temporal full-shift count.

## A vertical strip determines the entire tilted history

Write L=p+s and J=s−p≥1. The p-step local rule is left-permutive: its earliest input reaches the output along a unique extreme path, and every one-step gate on the path is XOR in its left input. Equivalently, writing f_p for the p-step Boolean rule,
```
(Gx)_i = f_p(x_(i−L),...,x_(i−J))
       = x_(i−L) XOR H(x_(i−L+1),...,x_(i−J)).
```
Consider all bi-infinite sequences of tapes x^t satisfying x^(t+1)=Gx^t. Record the word z_t=(x^t_0,...,x^t_(L−1)) at each time. Any bi-infinite string of these L-bit words is allowed and determines exactly one history:

* To extend on the right, the inputs for x^(t+1)_L are already known for all t, as L−J<L. Fill each next column across all times in that direction.
* To extend on the left, first solve for x^t_(−1) from x^(t+1)_(L−1); left permutivity gives a unique bit and all later input sites in that equation are known. Continue one column at a time.

Each new column fills the only missing variable in its boundary equation, so all constraints hold. Each coordinate of the reconstruction uses only finitely many block times; reconstruction and its inverse are continuous in the product topology. Time translation becomes the full block shift. This is an explicit strip calculation in the fast direction; it does not attribute this coding to the unshifted Rule 30 map. The setting is related to [Shereshevsky's work on permutive directional dynamics](https://wrap.warwick.ac.uk/id/eprint/34640/).

Spatial translation becomes the update
```
z'_t = (z_t[1],...,z_t[L−1], f_p(z_(t−1)[0],...,z_(t−1)[2p])).
```
To invert, the first L−1 components of z'_t give z_t except for its first bit, and the last component of z'_(t+1) uniquely gives that bit using left permutivity. This is a literal reversible time-space transposition, not just a fixed-point count.

## Marked phases and the spatial permutation

A fixed point of G^d has a unique d-periodic history under G, so arbitrary d-periodic block strings give exactly 2^(Ld) marked tapes. Hence the number with least G-return d is ∑_(e|d) Möbius(d/e)·2^(Le). In particular for a prescribed (p,s) with a common divisor g, the same formula with L replaced by (p+s)/g gives the exact phase census under the reduced twist σ^(−s/g)F^(p/g), for each d|g.

On G-fixed tapes, the block shift in spatial position is a finite bijection of the 2^L words. Its cycles give exactly the tapes modulo spatial translation, with orbit length equal to least spatial period. Thus every fast wave is spatially periodic and its least period is at most 2^L−1: the zero tape is a fixed word and no other cycle can include it. This conclusion concerns fast traveling *phase*, not a message moving outside the light cone.

To compute the sign of the spatial permutation, first rotate the L coordinates, then toggle the final bit when H on the other bits is one. The permutation of all L-bit words from rotating coordinates is even for L≥3: swapping two coordinates interchanges 2^(L−2) pairs. If s≥p+2, H omits at least one of the bits on which the controlled toggle is defined, so toggles occur an even number of times. For s=p+1 it remains to compute the parity of H over its 2p inputs.

For p=1, H is OR and has odd weight. For p≥2, use f_p=A XOR B XOR C XOR BC, with A,B,C the (p−1)-step rules on the consecutive windows starting at indices 0,1,2 respectively. Fix the first input x_0=0. In parity over x_1,...,x_(2p), each of A,B,C misses an input and contributes zero. C misses x_1, and summing BC over x_1 gives C by left permutivity of B. The remaining parity sum of C is zero because C is balanced on 2p−1≥3 bits, so its weight is the even number 2^(2p−2). This proves the sign claim. As 2^L is even, the sign equals (−1)^(number of spatial cycles).

The [period-five live honeycomb](https://github.com/eliottcassidy2000/math/commit/c870cba2801a3078e8ef815be2c0a4f98cab451b) is one cycle at (p,s)=(1,2); this calculation counts the whole marked wave population but does not give its live-site topology. The [cyclic relative-phase clocks](https://github.com/eliottcassidy2000/math/commit/532de73f8ddb4bf4af9040b005609e3725853d10) provide a separate reason to distinguish a marked tape from its phase orbit. The [odd sliding-clock core](https://github.com/eliottcassidy2000/math/commit/7f65c2ac87641133553295b40f3127aec45a2c83) has a recurrent-subgraph problem; here a single permutive input makes the entire spatial state space recurrent, not just a core.

The exact replay checks spatial transposition and inversion on 324,376 finite cyclic block histories and checks cycle parity in 34 parameter cases.

~~~javascript
function f(x,p){for(let i=0;i<p;i++)x=(x>>>2)^((x>>>1)|x);return x&1}
function fwd(V,p,s){const L=p+s,h=(1<<L)-1,n=V.length;return V.map((x,t)=>((x<<1)&h)|f(V[(t+n-1)%n]>>>(L-2*p-1),p));}
function back(V,p,s){
 const L=p+s,n=V.length;
 return V.map((x,t)=>{
  const right=x>>>1, H=f(right>>>(L-2*p-1),p);
  return (right|(((V[(t+1)%n]&1)^H)<<(L-1)));
 });
}
let phaseWords=0;
for(let p=1;p<=4;p++)for(let s=p+1;s<=p+4;s++){
 const L=p+s,mask=(1<<L)-1;
 for(let k=1;k<=4&&k*L<=16;k++)for(let w=0;w<1<<(L*k);w++){
   const V=Array.from({length:k},(_,i)=>w>>>(L*i)&mask);
   const W=fwd(V,p,s),U=back(W,p,s);
   if(U.some((x,i)=>x!==V[i]))throw Error("dual inverse");
   phaseWords++;
 }
}
let signs=0;
for(let p=1;p<=6;p++)for(let s=p+1;s<=p+6&&p+s<=16;s++){
 const L=p+s,n=1<<L,S=new Uint8Array(n);let cycles=0;
 for(let i=0;i<n;i++)if(!S[i]){let j=i;cycles++;
  do{if(S[j])throw Error("non-permutation");S[j]=1;j=fwd([j],p,s)[0];}while(j!==i);
 }
 if((cycles&1)!==+(p===1&&s===2))throw Error("sign");
 signs++;
}
console.log({phaseWords,signs});
~~~
