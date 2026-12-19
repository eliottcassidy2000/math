# A forbidden binary block for rational rays of Rule 90

The [stationary packet calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/9d2775359005872d082688cce4c75363c4a9fe00/abstract-concepts/rule90-stationary-center-exact-dyadic-packets.md) gives logarithmically many hits for asymmetric fixed seeds at a stationary observation site. A ray strictly inside the cone can have far more hits, but still cannot have positive density. At speed 1/3 the singleton gives an exact Fibonacci count.

## Statement

Fix integers 0<a<q and a finite initial seed. Observe Rule 90 at x(t)=t−2a floor(t/q); this fixes a specific parity-respecting rounding of the ray with speed 1−2a/q. There exists ε>0 such that the number of ones through time T is O(T^(1−ε)). More generally this holds for any bounded integer perturbation of x(t), even if chosen adversarially at each time. There are arbitrarily long intervals on which **the entire bounded-width strip** is zero. Hence every observed sequence on such a strip is either eventually zero or aperiodic, with zero density of ones in both cases.

## Proof: synchronized carry reset

At time t=qk+r, 0≤r<q, the singleton contribution from seed position j to x(t)+u is zero unless j−u is even. Otherwise the two binomial parameters are ak+(j−u)/2 and bk+r−(j−u)/2, where b=q−a. When both are nonnegative, the coefficient is one exactly when the two parameters have no shared set bit: expand (1+X)^t in characteristic two using the binary digits of t. The finite seed is their XOR.

Translate k by a fixed K large enough that all additive offsets in these finitely many products are nonnegative. Write k=K+v. Process v in binary, least significant digit first. For a product av+c, the carry starts at c and the next carry on a digit s is floor((carry+as)/2). Thus all carries are bounded by a single C≥max(a,b,all translated offsets), since each update preserves the interval [0,C]. Fix P with 2^P>C. A block of P zeros simultaneously clears every carry, no matter what lower digits preceded it.

Now choose L with 2^(L−1)≥max(a,b) and append L ones immediately after the P zeros in this low-to-high order. The low L bits of a(2^L−1) and b(2^L−1) are 2^L−a and 2^L−b. Their bit L−1 is set in both. Thus this one block excludes every possible contribution, for every residue r and every offset in the strip. Later bits cannot undo a lower bit. In each disjoint W=P+L digit block, exactly one word is forbidden by this argument. Among v<2^m there are at most 2^(m mod W)(2^W−1)^floor(m/W) candidates for any hit. Taking ε=1−log₂(2^W−1)/W gives the bound; multiplication by q only changes constants. Fixing the forbidden block starting at digit J while leaving the J lower digits free gives q·2^J consecutive times of complete strip zeros. Infinitely many ones plus these intervals preclude eventual periodicity.

This is a sufficient forbidden-word bound, not a claim that the exponent is sharp. On an outer ray a=0 or a=q the argument is unavailable; the singleton traces the leading edge with density one.

## Sharp count at speed 1/3

With a=1, q=3 and a singleton, the observation bit at time 3k+r is the indicator of k AND (2k+r)=0. For k<2^m and Fibonacci numbers F₀=0,F₁=1, the counts for r=0,1,2 are respectively
`F_(m+2), F_(m+1), F_(m+2)`.

- r=0: k has no adjacent ones. Its length-m binary words are independent sets on a path, counted by the two choices of an empty or occupied first site.
- r=1: the same rule with least significant bit forced zero. This gives F_(m+1), including the empty word at m=0.
- r=2: let k have j trailing ones, then a zero, unless all m bits are ones. In k+1, those j ones become zeros, the next bit becomes one, and the higher bits are unchanged. In the remaining i=m−j−1 bits of k, the least significant bit is forced zero by 2(k+1), and there are no adjacent ones. This yields F_(i+1) choices also for i=0. Add one for the all-ones word. The sum is F_(m+2).

The full interval 0≤t<3·2^m therefore contains exactly F_(m+4) ones. This gives Θ(T^(log₂ φ)) hits through arbitrary T by monotonicity between dyadic endpoints. The gaps proved above and the unbounded count settle aperiodicity for this observation. The same count holds on Rule 210’s invariant single-parity lane.

This links the binary carry mechanism to the adjacent-site path exclusion behind Fibonacci recurrences. For Gilbreath, the characteristic-two Pascal shadow can similarly turn a statement about one bit into a word constraint; it does not thereby control the integer absolute differences. In Rule 30, the additive image is only one term in the evolution. The all-zero intervals above are not prepared zeros for its nonlinear source term or proofs of any [single-impulse center prize question](https://rule30prize.org/).

## Replay

This checks the three Fibonacci counts through m=16, the kernel against direct CA evolution for three seeds and every interior a/q with q≤12 through t=256, and the carry block with several positive offsets. It prints 154583.

```js
const bit=(t,x)=>x>t||x< -t||(t-x)%2?0:Number((BigInt((t-x)/2)&BigInt((t+x)/2))===0n);
const F=[0,1];for(let i=2;i<25;i++)F[i]=F[i-1]+F[i-2];
let checks=0;
for(let m=0;m<=16;m++){
 const c=[0,0,0];
 for(let k=0;k<2**m;k++)for(let r=0;r<3;r++)c[r]+=bit(3*k+r,k+r);
 if(c.join()!==[F[m+2],F[m+1],F[m+2]].join())throw Error([m,c]);checks++;
}
function step(A){const B=new Set();for(const x of A)for(const y of [x-1,x+1]){if(B.has(y))B.delete(y);else B.add(y);}return B;}
for(const seed of [[0],[-4,0,2],[-5,-1,1,6]]){
 let A=new Set(seed);
 for(let t=0;t<=256;t++){
  for(let q=2;q<=12;q++)for(let a=1;a<q;a++){
   const x=t-2*a*Math.floor(t/q);
   if(Number(A.has(x))!==seed.reduce((acc,j)=>acc^bit(t,x-j),0))throw Error([t,a,q,x]);checks++;
  }
  A=step(A);
 }
}
for(let q=2;q<=10;q++)for(let a=1;a<q;a++){
 const b=q-a,L=1+Math.ceil(Math.log2(Math.max(a,b))),J=6;
 // Direct translated products with offset constants; zero padding is enough for all.
 const pad=Math.ceil(Math.log2(q+6))+1;
 for(let k=0;k<2**J;k++)for(let u=0;u<=5;u++)for(let v=0;v<=5;v++){
  const w=BigInt(k+2**(J+pad)*(2**L-1));
  if(!((BigInt(a)*w+BigInt(u))&(BigInt(b)*w+BigInt(v))))throw Error([q,a,k,u,v]);checks++;
 }
}
console.log(checks);
```
