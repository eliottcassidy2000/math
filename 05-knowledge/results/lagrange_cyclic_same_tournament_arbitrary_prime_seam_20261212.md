# The same ordinary tournament can harbor any binary integral seam

The preceding [rank fiber](./lagrange_spine_tournament_matrix_rank_fibers_20261212.md) had a characteristic-two phenomenon. Prompted by the marked integral comparison discussion, here is a stronger construction: the choice of characteristic need not be confined to 2.

## A triangular slot-isolation lemma

Let m≥1 and fix any three strict upper-triangular binary m-square matrices U_0,U_1,U_2. There exists one strong tournament T on 3m+5 vertices with three Hamiltonian spines P_0,P_1,P_2 sharing their actual first and last vertices. Pair any P_g as upper and P_h as lower in the two-tiling board. At a common m-element set J of port *positions*, the principal block is exactly U_g+U_hᵀ, and all entries joining J to its complement are zero. Thus it is an integral direct summand, not just a minor or a projected matrix.

To see this, take three groups A_0,A_1,A_2, each with m+1 vertices carrying its designated upper chart U_i. Orient all arcs uniformly A_0→A_1→A_2→A_0. For spine P_i traverse the groups in order A_(i−1),A_i,A_(i+1), using each group's fixed chart. Append common outer endpoints a,b with all their arcs forward except b→a. The chart is a directed Hamiltonian path and closes to a directed Hamiltonian cycle, so T is strong. In every spine all chords between the middle group and its preceding and following groups are forward. Chords from that group to the outer endpoints are forward as well. The m ports within the middle group are always the same positions. A chord indexed by two distinct ports i<j joins the vertex at position i to the one at j+1; hence mixed chords with exactly one port in J are forward, including those through a boundary port. Within J the two spines read U_g and U_hᵀ. Across both halves, only the first-to-last group mismatch can contribute intergroup entries, and those miss J.

In particular every zero-diagonal binary matrix M is an isolated seam of two spines on one and the same ordinary strong tournament: prescribe U_0=upper(M), U_1=lower(M)ᵀ, U_2=0 and choose (g,h)=(0,1). Keeping the lower spine P_1 fixed and replacing the upper spine by P_2 changes the middle block to lower(M); alternatively a nonzero U_2 gives an arbitrary second upper completion. No relabeling of the underlying tournament or change of the two endpoints is involved. Direct sums of several such directed 3-cycle modules, ordered transitively and sharing outer sentinels, yield independent controls on multiple disjoint middle blocks.

## Any prime can be the only bad prime of an isolated seam

In fact any integer q≥2 is the sole nonunit Smith entry of an isolated square seam, in some T with O(log q) vertices. Here is a small one-integer instance of the seminar's integral binary lift.

Write q in binary. Build a finite acyclic graph with stage vertices s_0,...,s_b, b=floor(log₂q). Between consecutive stages place two internally disjoint paths of length two. For each nonzero bit i, add a private length-two exit from s_i to a common sink t. There are exactly q paths from s_0 to t, all of even length. With topological order and strict upper adjacency A, D=I+A is binary unimodular and D⁻¹(s_0,t)=q by the finite alternating geometric sum. Border D as
```
B = [ D         e_t ]
    [ e_s0ᵀ     0   ].
```
Integer row and column operations reduce B to D ⊕ [−q]. For a binary matrix with zero diagonal, take
```
M = [ 0  B ]
    [ I  0 ] .
```
A block column permutation changes this to B ⊕ I, so its Smith list is all units plus q. Apply the lemma to M. The isolated middle block is invertible in characteristic zero and at exactly the primes not dividing q; on each prime divisor its rank drops by precisely one. The board's remaining ports may have other rank defects, so the claim concerns the isolated comparison, not invertibility of the whole board. Taking q prime or a prime power gives a single controlled bad characteristic. The earlier dyadic example is thus a feature of that four-vertex fiber, not an intrinsic limit of the two-tiling dictionary.

This is a finite integral comparison, not a Frobenius or positivity theorem. Its precise arithmetic analogy is that both ordinary endpoints can be held fixed while the relative choice of charts introduces a freely designed integral obstruction.

## Exact replay

All 4,689 choices of three upper charts and two rotations for m=1,2,3 are checked, including all mixed entries.

```js
const check=(x)=>{if(!x)throw Error("failed");};
const bit=(s,i,j,m)=>{let k=0;for(let a=0;a<m;a++)for(let b=a+1;b<m;b++,k++)if(a===i&&b===j)return s>>k&1;throw Error("bad chord");};
let checks=0;
for(let m=1;m<=3;m++){
  const l=m+1, n=3*l+2, bound=1<<(m*(m-1)/2);
  for(let A=0;A<bound;A++)for(let B=0;B<bound;B++)for(let C=0;C<bound;C++){
    const masks=[A,B,C];
    const group=(i)=>Math.floor((i-1)/l), slot=(i)=>(i-1)%l;
    const f=(i,j)=>{
      if(i>j)return !f(j,i); if(i===0||j===n-1)return i!==0||j!==n-1;
      const g=group(i),h=group(j);if(g!==h)return (g+1)%3===h;
      return slot(j)===slot(i)+1||!bit(masks[g],slot(i),slot(j)-1,m);
    };
    const w=(g)=>[0,...Array.from({length:3*l},(_,t)=>1+l*((g+2+Math.floor(t/l))%3)+t%l),n-1];
    for(let g=0;g<3;g++)for(let h=0;h<3;h++){
      const x=w(g),y=w(h), J=Array.from({length:m},(_,i)=>l+1+i);
      check(x[l+1]===1+l*g&&y[l+1]===1+l*h);
      check(x.slice(1).every((v,i)=>f(x[i],v))&&y.slice(1).every((v,i)=>f(y[i],v)));
      for(let i=0;i<n-1;i++)for(let j=0;j<n-1;j++)if(i!==j&&(J.includes(i)||J.includes(j))){
        const a=i<j?+!f(x[i],x[j+1]):+!f(y[j],y[i+1]);
        const z=!J.includes(i)||!J.includes(j)?0:i<j?bit(masks[g],i-l-1,j-l-1,m):bit(masks[h],j-l-1,i-l-1,m);
        check(a===z);
      }
      checks++;
    }
  }
}
console.log(checks+" exact boards");
```
