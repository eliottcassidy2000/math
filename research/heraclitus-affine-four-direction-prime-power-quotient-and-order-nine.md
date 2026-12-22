# Prime-power four-direction obstruction: exact order nine, harmonic counterfamilies, slope-field quotient

Dec 22, 2026. Extends Hardy's [affine plane fault-budget test](https://github.com/eliottcassidy2000/math/commit/244434c129b38275a0a55da9366da82c23b2e9c9), Gauss's all-prime residue obstruction, and Euler's [ternary quotient counterfamily](https://github.com/eliottcassidy2000/math/commit/bc4af668d2d793dac553be6cd2cf334c7287a95f). There is an exact small nonprime positive result and a much broader static counterfamily. The latter is not a live-erasure upper bound.

Normalize four directions to x,y,y-x,y-lambda x, lambda not 0,1. Let A,B,C,D be omitted label sets. The selected lines double-cover the plane iff no triple omitted lines concur, equivalently
    C disjoint B-A,
    D disjoint (B-lambda A) union (C+(1-lambda)A) union ((1-lambda)B+lambda C).
This formulation is invariant under translation independently normalizing 0 in A and B.

## 1. Exact live budget on EVERY order-nine four-direction plane

Use F9=F3[i]/(i²+1), element address a+3b. For every lambda=2,...,8 (all nonzero elements except 1), exhaust all A,B containing 0, each size>=2, and every C of size>=2 disjoint B-A. Compute the complete allowed D complement; any valid D of size>=2 must be its subset, so maximizing D is enough to exclude every omitted total >=11. The exact maximum omitted total is **8 at every lambda**, below the required 11. The feasible D-complement counts over anchor-normalized (A,B,C) are 336 at lambda=2 and 160 at each other lambda (1,296 total after all early eliminations). Witnesses at each lambda have sizes (2,2,2,2).

Thus an affordable clean path with <=3q-2=25 successes and at most q-2=7 in each direction is impossible. If a direction reaches 8 successes, Hardy's committed-direction argument forces an erasure on its next read, defeating that cap. Serial class replacement attains 26 successes. Hence exact live success budget G=26 and mixed one-lie/one-erasure attempts 28, for every four distinct directions at q=9. This is a finite arithmetic certificate, not an all-prime-power proof.

## 2. General slope-subfield quotient counterfamilies

Let K=F_{p^e} be a subfield containing lambda, Q=|K|, and F_q an extension of degree h=[F_q:K]. If h>=3, choose any surjective K-linear map pi:F_q -> K² and use the same pi on all labels. In V=K² let H=K times {0}. Omit
    A=V minus H, B=C={0}, D=H minus {0}.
No triple concurrence: B-A and B-lambda A are outside H; C+(1-lambda)A is outside H; (1-lambda)B+lambda C={0}, disjoint D. Pull back along pi. With t=q/Q², omitted sizes are ((Q²-Q)t,t,t,(Q-1)t), total q+t. As t>=Q>=3 (four distinct slopes require Q>=3), each size>=2. Trimming any t-2 labels while retaining size>=2 in every set gives a capped clean cover with 3q-2 successes. Without trimming its success count is 3q-t. This extends the ternary counterfamily to arbitrary characteristic and every lambda that lives in a subfield with extension degree at least three.

There is a stronger one-dimensional quotient whenever lambda generates a proper subgroup of K^×. Take pi:F_q -> K, with t=q/Q>=2, and A=B={0}. Let C be a nonempty proper union of multiplicative lambda-orbits on K^× and D=K^× minus C. Then C,D disjoint and D misses lambda C, while 0 is absent from both. Thus the complementary triple tests pass. The four pulled-back sizes sum to q+t and are all >=2. In particular for ANY odd p>=5, EVERY extension degree >=2 and harmonic slope lambda=-1, choose C={1,-1}, D=Fp^× minus C. The clean obstruction already fails at p², with total omitted q+q/p. This is genuinely outside the all-prime residual argument, not a counterexample to Gauss's prime theorem.

Neither construction gives an adaptive upper bound below 3q-1: a late erased line can require replacing a whole fiber of missing coverage. The quotient protects the static predicate but forgets the physical erasure location. It would be an error to identify the clean and chronological optimum. Order nine is independently settled above.

## Exact order-nine replay

Use integer addresses 0..8 and the literal field operations:
```js
const q=9,U=(1<<q)-1,add=(a,b)=>((a%3+b%3)%3)+3*((Math.floor(a/3)+Math.floor(b/3))%3),neg=a=>((3-a%3)%3)+3*((3-Math.floor(a/3))%3),mul=(a,b)=>((a%3*(b%3)-Math.floor(a/3)*Math.floor(b/3)+9)%3)+3*((a%3*Math.floor(b/3)+b%3*Math.floor(a/3))%3),sub=(a,b)=>add(a,neg(b));
let L=Array.from({length:1<<9},(_,i)=>Array.from({length:9},(_,j)=>j).filter(j=>i>>j&1));
for(let lam=2;lam<9;lam++){let best=0,checks=0;
for(let a=1;a<=U;a+=2)for(let b=1;b<=U;b+=2){let A=L[a],B=L[b];if(A.length<2||B.length<2)continue;let FC=0,FD=0;
for(let x of A)for(let y of B){FC|=1<<sub(y,x);FD|=1<<sub(y,mul(lam,x))}
let avail=U^FC;
for(let c=avail;c;c=(c-1)&avail){let C=L[c];if(C.length<2)continue;let D=FD;
for(let x of A)for(let z of C)D|=1<<add(z,mul(sub(1,lam),x));
for(let y of B)for(let z of C)D|=1<<sub(y,mul(lam,sub(y,z)));
let T=L[U^D];if(T.length<2)continue;checks++;best=Math.max(best,A.length+B.length+C.length+T.length)}}
console.log({lam,best,checks});}
```
All seven outputs have best=8. This covers every normalized lambda and one representative of every translation orbit without assuming anything about anharmonic symmetry or automorphisms.

## Three fresh archive connections

- [July retained affine origins through quotient maps](https://github.com/eliottcassidy2000/math/commit/16e1db153f91b9d1fa96903154558d34e053066f): use one fixed linear projection for all four labels; independent coordinate quotients would lose shared incidences.
- [S21 half-tiling perpendicular coordinate grids](https://github.com/eliottcassidy2000/math/commit/f0e80b4ac42f71af7b7bff0ca01db32bdc3fb1e4): span and anti-diagonal are physical coordinate directions, not automatically isomorphism-preserving symmetries; here x+y and y-x support a genuine harmonic grid, with a separately proved projection.
- [S74 affine-CJJ gap-word/relation quotient](https://github.com/eliottcassidy2000/math/commit/874c6213bfb18f1f536b83a63ec1ad17e4227891): identical residue profiles can conceal different integer gaps. Likewise a quotient proves static omission feasibility but forgets how costly a named physical erasure is. Retain the actual erasure mark before claiming a live strategy.

This is a marked incidence theorem on square-matrix directions, not an unmarked tournament enumeration or full Erdős conclusion.
