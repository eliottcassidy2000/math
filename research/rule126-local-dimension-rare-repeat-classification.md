# All minimum-dimension Rule 126 column addresses have rare repeated digits

The [common weight bound](https://github.com/eliottcassidy2000/math/blob/05670feadd4b47c70e60247da473ae05151dfa5b/research/rule126-stationary-frontier-quantitative-interior-modulus.md) and [Euler's alternating extremizers](https://github.com/eliottcassidy2000/math/blob/763f51a85e22d605c37fb8faf2cae88946c07b24/research/euler-rule126-sharp-cylinder-exponent-alternating.md) give the least possible local dimension γ=log₂(ρ/θ)=0.706676… for both limiting column laws. Alternation is not required at every scale. **An address attains this dimension if and only if its adjacent repeated digits have density tending to zero.** This is a classification of the extremal local dimension, not a claim that the transport frontier has that same sharp modulus.

For a length-n address w, let R(w) be the number of positions with equal consecutive digits. In either measure there are fixed constants c,C>0 such that its physical dyadic cylinder I_w satisfies

    c (θ/ρ)^n · 5^(−R(w)−1)
      ≤ μ(I_w)
      ≤ C (θ/ρ)^n · (4/5)^max(0,ceil((R(w)−1)/3)).

Here ρ=(3+√17)/2 and θ is the root of θ⁴−θ³−3θ²+2 in (2.18227,2.18228). Counting repeated pairs is unchanged by reversing a word between physical and matrix action order.

## Upper bound: a repeated pair loses a definite factor

Use the common weight vector w from the interior-modulus proof. For the four three-digit words whose final pair repeats, namely 000,011,100,111, their positive operators obey M_word w≤(4/5)θ³w. The table below certifies the inequality using rational entry intervals for w and the weaker rational bound θ>2182/1000. The other words, of any length m, obey M_word w≤θ^m w. Any repeat other than the one starting in the first position supplies a bad triple ending at that repeated pair. A greedy selection finds at least ceil((R−1)/3) disjoint such triples: selecting the earliest bad triple excludes at most two subsequent starts. Apply the norm estimates multiplicatively along the word, and bound each terminal by a fixed multiple of w.

## Lower bound: concatenate alternating runs through two anchors

Take the two common anchors to be states 1 and 5 of the carry table. They belong to both exact equality registers G₀,G₁ of the alternating bound. From either anchor a single digit can hit an anchor and gives positive terminal mass in either law. For a two-digit alternating block the image of the indicator of the anchors is at least one on its whole relevant register; the same is true of either terminal indicator. Because w≤1 and θ²<5, each of these two-step vectors dominates θ²w/5 on the appropriate register. For longer alternating blocks prepend its alternate digits. All positive destinations stay in the correct next register and the w bound is an exact equality, so an alternating block of length m gives at least θ^m/5 accessible mass at either anchor, including length one. Use the terminal indicator for the last block.

Split a word at every repeated pair into R+1 nonempty alternating blocks. Chain the lower bounds through the anchor pair and use the positive Perron mass of state 1 at the start. The result is the displayed lower bound after normalization by ρ^n.

## From cylinder to point dimension

At radius comparable to 2^(−n), a ball intersects only a bounded number of neighboring level-n cylinders. Passing to an adjacent binary address changes its repeat count by at most two: the carry flips one pivot and a homogeneous tail, not the repeat status within that tail. The ball also contains the cylinder of its center at a fixed number of subsequent levels. Thus both cylinder estimates hold for ball masses with different fixed constants and an O(1) error in R. Vanishing repeat density forces the ordinary local dimension to be γ. If the upper repeat density is positive, there is a sequence of radii whose logarithmic dimension exceeds γ by a fixed amount. This proves the iff, including non-alternating extremizers. The entire extremal set has Hausdorff dimension zero: at level n at most 2Σ_{j≤εn} binom(n−1,j) words have ≤εn repeats, with entropy exponent tending to zero as ε decreases. There are uncountably many such addresses, for instance by choosing repeats independently at a sparse set of possible positions.

## Small exact check

Use the marked transition order of the earlier carry reader. The lower and upper integer arrays enclose 10,000w (verify by θ∈(2.1822709,2.1822710) in its defining polynomial and the rational expressions for w).

~~~js

const E=[[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,9],[0,10],[1,11],[1,12]],[[0,4],[1,5]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,13],[0,14],[1,15],[1,16]],[[0,1],[1,8]],[[0,9],[1,12]],[[0,10],[1,11]],[[0,1],[0,3],[1,6],[1,8]],[[0,1],[0,3],[1,6],[1,8]],[[0,2],[0,4],[1,5],[1,7]],[[0,2],[0,4],[1,5],[1,7]],[[0,14],[1,15]],[[0,13],[1,16]]],C=[1,1,0,0,0,1,0,1,0,0,0,0,0,1,1,1,0],P=[1,1,0,0,0,1,0,0,1,0,0,1,1,0,0,0,0],G=[[0,1,5,7,8,11,12,15,16],[0,1,3,4,5,9,10,13,14]];
const upper=[10000,10000,0,7241,4583,10000,0,7241,4583,3621,3621,7901,7901,7901,7901,3621,3621].map(BigInt), lower=[10000,10000,0,7240,4582,10000,0,7240,4582,3620,3620,7900,7900,7900,7900,3620,3620].map(BigInt);
const M=(a,b)=>E.map(row=>row.reduce((s,[x,j])=>s+(x===b?a[j]:0n),0n));
for(const p of ["000","011","100","111"]){
 let x=upper;for(const b of [...p].reverse())x=M(x,+b);
 // θ > 2182/1000. Use a rational lower bound in the denominator.
 if(x.some((z,i)=>5n*1000n**3n*z>4n*2182n**3n*lower[i]))
  throw Error("bad triple contraction");
}
const anchor=E.map((_,j)=>j===1||j===5?1n:0n);
for(const y of [anchor,C.map(BigInt),P.map(BigInt)])for(let b=0;b<2;b++){
 const x=M(M(y,1-b),b),z=M(y,b);
 if(G[b].some(i=>x[i]<1n)||z[1]<1n||z[5]<1n)
  throw Error("missing alternating anchor");
}

~~~

These are local dimensions of the two Rule 126 column marginals. No implication for a Rule 30 prize is drawn.
