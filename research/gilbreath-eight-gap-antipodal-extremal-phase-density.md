# Extremal eight-gap wheel phases have density 1/24 before fixing the start

The [positive eight-gap plateau](https://github.com/eliottcassidy2000/math/blob/7b0062eb3d1feaf0507d8286df272617fd8c46cb/research/gilbreath-positive-eight-gap-exact-next-prime-cutoff.md) has strongest possible next-prime survival of 4p−2 gaps. Fix its nonzero period parameter L modulo a prime p≥11, and vary the two shape residues (x,a). The number attaining that bound is

    p²/24 + O(p).

With a physical starting phase fixed, among p³ shape-and-start residues the count is p²/48+O(p) when the phase is 2 or 6 (zero-indexed in the representative below), and zero at the other six phases. In contrast with the broader [parity-balanced phase law](https://github.com/eliottcassidy2000/abstract-structures/blob/4e26799d53f252b9cdd58079db0890fc3d64b7e6/abstract-concepts/gilbreath-even-period-marked-phase-binomial-tail.md), these are the parameters of the actual positive high-plateau shape, with its own smaller extremal cutoff. They measure residue classes, not prime probability.

## Shape geometry in a two-dimensional square

Scale x,a,b by L^{-1} in F_p so L=2x+2a+b=1. Use
    (x,x+b,x+a+b,x+a,x+2a,x+2a+b,x+a+b,x+a).
With f_i the eight forbidden endpoints modulo 8p anchored at f₀=0, f₅−f₁=4p. An empty arc of length 4p must be bounded by this pair: both antipodes have to lie in its complementary closed semicircle, and only the endpoints of a semicircle can fit an antipodal pair. Thus the six other hits must all lie in one open semicircle measured from f₁.

Use coordinates X,A in [0,1) obtained by taking residues x/4,a/4 modulo p and dividing their least nonnegative representatives by p. Let q=1/4 when p≡3 mod 4, and q=3/4 when p≡1 mod 4: the normalized residue of 1/4 is q+O(1/p). The six phases (f_i−f₁)/(8p), i=0,2,3,4,6,7, modulo one, are within O(1/p) of

    X; X+2A−q; 2X+3A−2q; X+2A−2q; X−3q; 2X+A−4q.

This follows by subtracting the endpoint prefix sum at phase 1 in the formula for f_i. The errors are bounded uniformly in both coordinates; using circular distance makes the reduction valid at the wrap. Consequently the exact classification can differ from testing the associated open semicircles only within O(1/p) strips along finitely many straight lines. On the p×p square grid these strips contain O(p) points. A polygon has its area times p² lattice points up to the same O(p) boundary error.

For either q, translating (X,A) by (1/2,1/2) modulo one interchanges the semicircles in the limiting conditions. Negating both coordinates changes q to 1−q and also interchanges the semicircles. It therefore suffices to calculate q=1/4 with target [0,1/2] up to boundaries. The X conditions restrict 0≤X≤1/4. Write B=X+2A; the two B tests put B in [1/2,3/4] or its translate [3/2,7/4]. In the first branch the remaining conditions are 2X+A≤1/2 and 2X+3A≤1. In the second they are 2X+A≥1 and 2X+3A≥5/2. Intersecting the half-planes yields the quadrilaterals with cyclic vertices

    (0,1/4), (1/6,1/6), (1/8,1/4), (0,1/3);
    (1/4,2/3), (1/4,3/4), (1/12,5/6), (1/8,3/4).

Each area is 1/96 by the shoelace formula. One semicircle thus has area 1/48, and both disjoint interiors together have area 1/24. Even at finite p the two counts agree: rotating the shape by four gaps transforms (x,a) into (x+2a,−a), preserving L and interchanging the two antipodes. This is a permutation of the residue parameters; physical a is still lifted positive afterwards.

## Keeping the physical start

There is only one empty arc with length 4p because the other six hits lie in its complement. A window of 4p−2 gaps fills the entire open arc, so it starts one endpoint after f₁ or one after f₅, forcing phase 2 or 6. Varying the start residue shifts the hit set by multiples of eight: for any chosen antipodal endpoint there is exactly one shift making the marked start the endpoint immediately after it. This gives the separate p³ denominator and the two phase-specific counts.

Related [marked spine observations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) distinguish a rotating shape from a physical address. The difference here is numerical: a positive fraction of shapes realize the maximum, but only a fraction of order 1/p of marked shape-and-start choices do.

```js
const mod=(a,p)=>(a%p+p)%p;
function hh(p,x,a){
 const b=mod(1-2*x-2*a,p),g=[x,x+b,x+a+b,x+a,x+2*a,x+2*a+b,x+a+b,x+a], k=Array.from({length:p},(_,i)=>i).find(i=>4*i%p===1);
 let z=0;return g.map((h,i)=>{const f=8*mod(-z*k,p)+i;z=mod(z+h,p);return f;});
}
function test(p){let max=-1,out=[];for(let x=0;x<p;x++)for(let a=0;a<p;a++){
 const f=hh(p,x,a).sort((a,b)=>a-b),G=Math.max(...f.map((g,i)=>(f[i+1]??f[0]+8*p)-g));
 if(G>max){max=G;out=[];} if(G===max)out.push([x,a,f]);
}return [p,max,max/p,out.slice(0,2),out.length];}
function counts(p){
 let N=[0,0];
 for(let x=0;x<p;x++)for(let a=0;a<p;a++){
  const f=hh(p,x,a);
  const D=f.map((v,i)=>i===1||i===5?null:mod(v-f[1],8*p)).filter(x=>x!==null);
  if(D.every(x=>x<4*p))N[0]++;
  if(D.every(x=>x>4*p))N[1]++;
 }
 return N;
}

for(const [p,n] of [[11,2],[13,4],[29,18],[67,90],[101,216],[199,816],[401,3366]]){
 if(counts(p).join()!==[n,n].join())throw Error('count '+p);
}
```
