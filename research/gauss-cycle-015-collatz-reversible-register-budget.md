# Exact reversible register budget for finite Collatz descent histories

Cycle 30/223, 000015. The source processor semantics distinguishes verified state transitions from observer assumptions. No instruction timing/side-channel technique is used. The following is a standalone information theorem for a deterministic functional graph.

## General reversible finite-horizon lifting
Given finite initial set S of states and deterministic map T, horizon H, let K=max_{0<=t<=H,y}|S intersect (T^t)^(-1)(y)|. The least number of values in an added history register for a time-dependent reversible realization of all those first H steps is EXACTLY K. Use a finite ambient carrier containing all trajectories of S. Necessity: distinct starting states cannot map to the same lifted state after the same t under a composition of permutations. Sufficiency: at each t assign distinct marks to the at most K initial states ending at any y. This defines an injection of S into ambient carrier times register, with t=0 marks fixed. Consecutive injections define a bijection of their equally sized images; it extends to a permutation of the full finite ambient set. This is time-dependent and finite-horizon, not a reversible autonomous model for the infinite Collatz map.

## Collatz inverse fiber
Use shortcut T_+(x)=x/2 if even, (3x+1)/2 if odd. Define B_t(y)=#positive x with T_+^t(x)=y. Then B_0=1 and
 B_t(y)=B_(t-1)(2y)+1[y≡2 mod3] B_(t-1)((2y-1)/3).
All preimages are distinct because each starting x has a unique path. B_t is exactly a function of y mod3^t (period divides 3^t), by induction on the affine inverse branches. The sum over these residue classes is EXACTLY 4^t: even-branch labels cover the preceding residues three times and the odd branch y=3k+2 maps to 2k+1, a bijection mod3^(t-1).

Let M_t=max B_t. Then (4/3)^t<=M_t and M_(a+b)<=M_a M_b by splitting depth. The worst-case K from the general lifting lemma over every finite starting set, H=t, is exactly M_t, since B_j nondecreasing for any y (every state has an even preimage), and one can take the complete extremal depth-t preimage fiber as the starting set. Thus the limiting per-step worst history storage rate exists by subadditivity of log M_t.

Exact dynamic replay through depth16, total 64,570,080 residue evaluations:
 M_t=2,3,5,7,10,14,20,26,36,48,64,84,112,149,199,266.
At 16 the first maximum representative is y=8,968,067 and six residue classes attain the maximum. Sum check 4^t at every stage. Therefore the limiting storage rate lies in
 log2(4/3)=0.415037499... <= lim log2(M_t)/t <= log2(266)/16=0.503455152...
(the upper base 266^(1/16)=1.41760456...). At first rungs the naive Fibonacci upper recurrence arises from the even predecessor being unable to branch immediately at y≡2; its bound first fails to be sharp at t=4 (7 vs8).

For the negative-sign rail on positive magnitudes, T_-(x)=(3x-1)/2 when odd, the inverse odd gate is y≡1 mod3 and (2y+1)/3; the residue array is reflected y->-y. Thus the entire inverse-fiber census and exact reversible storage bounds coincide on both rails, while their integer forward basin structure need not coincide.

Replay:
```js
let a=new Uint16Array([1]),p=1;
for(let t=1;t<=16;t++){
 let b=new Uint16Array(p*3),M=0,c=0,first=0,sum=0;
 for(let y=0;y<b.length;y++){
  let v=a[(2*y)%p];
  if(y%3===2)v+=a[((2*y-1)/3)%p];
  b[y]=v;sum+=v;
  if(v>M){M=v;c=1;first=y}else if(v===M)c++;
 }
 if(sum!==4**t)throw Error(t);
 console.log(t,M,c,first);a=b;p*=3;
}
```
No unbounded trajectory descent or Collatz convergence follows; this gives a quantitative required information budget for the user's proposed tournament-sized history carrier rather than asserting its success.

## Archive joins
- [Reversible history attraction vs exact arrival](https://github.com/eliottcassidy2000/math/commit/a0d8d0696df3c3844d878effc6689b3154e4dfee): a true reversible section cannot remove noninjectivity; the exact finite mark budget now prices it.
- [September ternary reverse-tree audit](https://github.com/eliottcassidy2000/math/commit/bd80e3aaf946bd80d01e388fe3c5c4ef412a12f8): depth determines ternary residue precision, and the exact recurrence aggregates all inverse paths.
- [March Stern-Brocot / Cayley addresses](https://github.com/eliottcassidy2000/math/commit/f47efe93ebe87629f73cad0d5a1a8c7effec40db): a growing tournament address has a natural capacity scale to compare with the measured inverse entropy.
- Peer support-three essential-cover cactus: a local branch count is not an accurate global reachability count; compatible residue constraints lower the apparent Fibonacci branching frontier.
