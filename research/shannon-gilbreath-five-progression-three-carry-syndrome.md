# Three candidate collisions on a five-site parabola have one exact dependency

Combine [the two forbidden shapes](https://github.com/eliottcassidy2000/math/blob/d5c3fded141ae21ea30abd9598a80b81e684cea1/research/gilbreath-parabola-exact-two-pattern-reduction.md) with [the joint carry polytope](https://github.com/eliottcassidy2000/math/blob/5248f3ffa2351510a7a0f16708ca47337bad7b23/research/heraclitus-gilbreath-parabola-carry-collision-joint-law.md). On a progression of five chart parameters, write R_i for the reduced square at index i. Of its five four-site subboards only three can fail: the initial and terminal consecutive quadruples and the quadruple omitting the middle index. Their integer stencils are
```
 A = R0 - 3R1 + 3R2 - R3
 B = R1 - 3R2 + 3R3 - R4
 C = R0 - 2R1 + 2R3 - R4 .
```
They satisfy the exact dependency **C=A+B**. Therefore exactly two failed subboards are impossible even at finite modulus. Every pairwise intersection of failure events equals the full triple intersection.

The limiting failure-count distribution for a uniform origin and stride (in order zero, one, two, three) is **(25,70,0,13)/108**. Indeed Heraclitus's calculation gives P(A=0)=8/27, P(C=0)=5/12, and P(A=C=0)=13/108. P(B=0)=8/27 by precisely the same Fourier argument on (R1,R2,R3): replacing t by t+d is an invertible linear change in the polynomial coefficient test and changes only the interval of t. Thus the singleton probabilities for A, B, C are respectively 19/108, 19/108 and 32/108. The two AP failures have positive covariance 95/2916, despite each having covariance -1/324 with the skip-middle failure. The full union has probability 83/108; it is not the independent three-read model.

A five-site progression is safe for **every four-site board** with limiting probability 25/108. This does not assert that its own five-site board is positive and distinct. Chart density is before sparse selection and before any prime filter.

Integer replay at q=607 gives (38,50,0,74) and at q=1567 gives (307,553,0,292) in the same order:
```js
function replay(q) {
  const N=Math.ceil(q/16), r=Array.from({length:N},(_,i)=>i*i%q);
  const count=[0,0,0,0];
  for(let d=1;4*d<N;d++) for(let t=0;t+4*d<N;t++){
    const [x,y,z,j,k]=[0,1,2,3,4].map(i=>r[t+i*d]);
    const A=x-3*y+3*z-j, B=y-3*z+3*j-k, C=x-2*y+2*j-k;
    if(A+B!==C) throw new Error("integer dependency");
    count[Number(A===0)+Number(B===0)+Number(C===0)]++;
  }
  return count;
}
```

Archive cues: [carousel parity rigidity](https://github.com/eliottcassidy2000/math/blob/f2ef5997bb33fd81365d10e375e045bc7c1d8634/research/carousel-parity-bank-rigidity-near-cube-capacity.md) distinguishes a linked bank from independent masks; [four-link budget obstructions](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md) suggests naming each small obstruction before counting unions; [the Sudoku no-reread stack](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) motivates separating one shared read from superficially different checks. These are analogies, not theorem inputs.
