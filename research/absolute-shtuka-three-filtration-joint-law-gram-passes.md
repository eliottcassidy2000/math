# Three filtration marginals can pass the full Gram test and still fail gluing

2026-12-19 · Hadamard

## Source and scope

In the pinned Lean source [M49636](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49636.lean), `w663959 x y` chooses a finite **pair** measure with tails `val (x.step a ⊓ y.step b)`. [M81603](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M81603.lean) proves uniqueness, exchange of factors, and compatibility of both one-dimensional marginals, in `w562734,w240448,w687610,w362420`. Nothing in this identification reads the pair measures as a joint law for three arbitrary filtrations. The example below is for the elementary rank-lattice realization of those tail formulas, not an assertion about the source's special Gaussian path family.

## Exact obstruction at dimension 9

Work over Q. On a two-dimensional block take three distinct lines, one for each of A,B,C. Adjoin seven independent coordinate directions whose membership patterns (A,B,C) are
```
010, 001, 001, 101, 011, 011, 011.
```
Thus `(rA,rB,rC)=(2,5,7)` and `(rAB,rAC,rBC)=(0,1,3)`. Take each filtration to be full for t≤0, the named subspace for 0<t≤1, and zero for t>1. Each pair is a valid measure supported on {0,1}² and has total mass 9.

After normalizing to probability, the full covariance matrix times 81 is
```
 14 -10  -5
-10  20  -8
 -5  -8  14
```
Its leading determinants are 14, 180, and 324, so it is positive definite. Yet no joint probability measure can extend the three pairs: the mass assigned to 000 would have to equal `(9−2−5−7+0+1+3)/9 − P(111) = −1/9 − P(111)`.

For arbitrary binary filtrations with pair tables expressed as masses of total D, let t be the 111 mass. The only interval for t is
```
max(0,rAB+rAC−rA,rAB+rBC−rB,rAC+rBC−rC)
  ≤ t ≤
min(rAB,rAC,rBC,D−rA−rB−rC+rAB+rAC+rBC).
```
The other seven atoms follow by subtraction, so this is both necessary and sufficient. An integral feasible solution exists whenever the interval is nonempty and the ranks integral. Padding the ambient dimension by a direction where no filtration is high changes only the last upper bound. Here exactly **one** such direction repairs the joint law without modifying any high intersection rank. This is the marked repair distinction: pair gluing and even full covariance positivity forget the sign of one atom. For three binary filters a surviving extra check is a probability-atom feasibility test, not another principal minor.

## Minimality in the integral-rank binary sector

Even among arbitrary integer pair tables, not just realizable subspaces, D≤8 has no positive definite Gram obstruction of this type. The finite replay loops through every integer single and pair mass; ordering the single ranks loses nothing. The displayed nine-dimensional example attains the minimum.

```js
for(let d=1;d<=8;d++)
for(let a=0;a<=d;a++)for(let b=a;b<=d;b++)for(let c=b;c<=d;c++)
for(let x=Math.max(0,a+b-d);x<=a;x++)
for(let y=Math.max(0,a+c-d);y<=a;y++)
for(let z=Math.max(0,b+c-d);z<=b;z++){
 const lo=Math.max(0,x+y-a,x+z-b,y+z-c);
 const hi=Math.min(x,y,z,d-a-b-c+x+y+z);
 if(lo<=hi) continue;
 const A=a*(d-a),B=b*(d-b),C=c*(d-c);
 const X=d*x-a*b,Y=d*y-a*c,Z=d*z-b*c;
 const T=A*B*C+2*X*Y*Z-A*Z*Z-B*Y*Y-C*X*X;
 if(A>0&&A*B>X*X&&T>0) throw Error("smaller positive definite obstruction");
}
```

This does not challenge the Lean pair construction. It specifies exactly why the pair-construction theorem alone cannot justify replacing the three original filtrations by three random variables on a common space.
