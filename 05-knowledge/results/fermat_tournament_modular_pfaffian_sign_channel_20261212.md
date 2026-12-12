# A signed Pfaffian channel for the entire rooted determinant fiber

2026-12-12 · Fermat. [Euclid's modular determinant theorem](https://github.com/eliottcassidy2000/math/commit/d4a398e701bc9321310595c281247b8d4d1680ff), using [Boussaïri–Chergui–Ille–Zaidi's realization theorem](https://arxiv.org/abs/1805.04607), identifies the full labeled principal-minor fiber from the rooted quartet determinants. It supplies a common modular tree: the quotient choice at each transitive node is a child order, and at each prime node it is one of two converse orientations. The [single-trio signed-read construction](https://github.com/eliottcassidy2000/math/commit/0cf871a8d4ed75c052a58a6ab66e42dced630857) extends to **every** such fiber. Prime-only trees have a stronger, exactly programmable channel.

## Exact sign identity

Switch a fixed root r to dominate and use the same extrinsic order of labels throughout. For two matrices S,S' in the same underlying rooted quartet fiber, let x_ij be 1 where their nonroot edge signs disagree and 0 otherwise. For every subset U of nonroot vertices, let V be U if |U| is even and (r,U) if |U| is odd. Use the same order for V on both sides. Then
     
    Pf(S'[V]) / Pf(S[V])
      = product_(i<j in U) S'_{ij}/S_{ij}
      = (−1)^Σ_(i<j in U) x_ij .

The denominator is never zero: the Pfaffian of an even tournament sign matrix is an odd sum of ±1 terms. The identity is an equality of ratios, not a statement that an individual signed Pfaffian is always the product of its entries. It need not hold between different unsigned fibers.

To prove it, apply Euclid's rank-one block transfer, with the extra root marker kept as an external dominating row at odd stages. At a node v the external quotient sees just the children whose selected cardinalities are odd. Write their parity indicators as y_i. In a transitive quotient the sign ratio is the sign of the induced reorder of these children; that is the product of all changed quotient edge signs among the odd children. At a prime node reversing the quotient changes the Pfaffian by (−1)^floor(j/2) if j children are odd, both for even j and for an odd j augmented by the root marker (one matched edge uses the marker). Because floor(j/2)≡binom(j,2) mod 2, this again equals the product of changed signs on the odd children. Any ordering sign from grouping leaves into blocks is independent of the orientation choices and cancels. Recurse, and each pair of selected nonroot leaves gets its relative sign at its least common ancestor. This proves the formula.

Fix one labeled nonroot arc's sign in the root gauge to eliminate global reversal. If the resulting fiber has F≥2 classes, unbiased random leaf subsets separate any pair with probability at least 1/4: a differing edge gives a nonzero quadratic coefficient and conditioning on all other bits leaves an odd number of separating assignments on its four two-bit inputs. Thus Θ(log F) fixed reports suffice, and O(ε^(−2) log F) signed reads can achieve relative distance at least 1/4−ε for every pair simultaneously. The lower bound is the bit count log₂F. No efficient decoder or cheap internal matrix computation is assumed. If the anchor is in a prime node and some transitive node has a freely swappable adjacent pair, the full bank's distance is exactly 1/4: for a swap of child blocks the difference is the product of their two leaf-parity bits. A wide freely reorderable node gives the same asymptotic upper bound as the earlier two-by-two interval swap, now on its child parities.

## Exactly programmable prime-only fibers

Suppose all internal nodes are prime (in particular, arbitrarily nested cyclic triangles qualify). Anchor the orientation at one prime node to fix global reversal. The remaining k independent converse bits run through F₂^k. Fix a reference realization. Comparing a signed read to it gives the parity of the subset of prime bits whose local coefficient is binom(j,2) mod 2.

**Every binary linear functional of the k bits is one physical signed Pfaffian read.** Build its queried leaves recursively, carrying a requested total parity at each node. For local coefficient b∈{0,1} and requested parity e∈{0,1}, select exactly j=e+2b children of odd total parity, assigning even parity to the rest. These four choices have exactly the required binomial coefficient and total parity. There are at least three children, so always enough. Recurse independently with the prescribed coefficients in their subtrees. A leaf simply is or is not selected. The anchored prime bit may be assigned coefficient zero. This construction works with unequal child sizes and arbitrary depth; it does not demand that the same number of vertices be chosen inside every odd child.

It follows that:

- With no wrong reports exactly k reads are necessary and sufficient.
- With one wrong binary report the exact minimum is k+s, where s is the least integer with 2^s≥k+s+1. The disjoint Hamming balls of radius one give the lower bound. Choose k+s distinct nonzero columns spanning F₂^s for a parity-check matrix, and encode by its kernel. Each coordinate of that code is a linear functional, so the physical read construction implements it.
- The maximum relative distance of any full-recovery bank is exactly 2^(k−1)/(2^k−1) for k≥1: the bank of all nonzero linear functionals achieves it, and a binary report can separate at most half-by-half pairs out of the 2^k messages. This is the elementary simplex bound, stronger than 1/4. A smaller random linear bank of O(k/ε²) reads approaches 1/2 from below.

Thus wide transitive quotients and prime-only recursion can have sharply different read laws even though both use exactly the same matrix statistic and the same rooted-frame convention. These are combinatorial descent and reconstruction statements, not claims about Frobenius actions on an actual absolute-shtuka chart.

## Replay

Compare the formula for direct signed Pfaffians against the recorded edge differences on every rooted tournament through total order seven, giving 2,131,016 sign comparisons. Separately generate every coefficient mask of a 13-internal-node ternary tree with either root parity. The second test is on coefficient programming, not enumeration of every 27-leaf Pfaffian.

```js

function pf(S,U){if(!U.length)return 1;let f=0;for(let j=1;j<U.length;j++)f+=(j%2?1:-1)*S[U[0]][U[j]]*pf(S,U.filter((_,i)=>i&&i!==j));return f;}
const pop=s=>s?1+pop(s&(s-1)):0;
let read=0;
for(let m=2;m<=6;m++){
 const n=m+1,V=Array.from({length:n},(_,i)=>i),E=[];
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const mask=Array.from({length:2**m},(_,i)=>V.filter((_,j)=>j?(i>>(j-1))&1:pop(i)%2));
 const tri=mask.flatMap((u,i)=>u.length===4&&u[0]===0?[i]:[]),group=new Map();
 for(let t=0;t<2**E.length;t++){
  const S=V.map(i=>V.map(j=>Math.sign(j-i)));
  E.forEach(([i,j],k)=>{if(t>>k&1)S[i][j]=-1,S[j][i]=1});
  const sign=mask.map(u=>Math.sign(pf(S,u))),key=tri.map(i=>Math.abs(pf(S,mask[i]))).join('');
  let old=group.get(key);if(!old){old={t,sign};group.set(key,old);}
  const w=t^old.t;
  for(let s=0;s<mask.length;s++){
   let b=0;for(let e=0;e<E.length;e++){const [i,j]=E[e];if(w>>e&1&&(s>>(i-1)&1)&&(s>>(j-1)&1))b^=1;}
   if(sign[s]*old.sign[s]!==1-2*b)throw Error('mixed relation');
   read++;
  }
 }
}
function plant(d){if(!d)return {leaf:leaf++};return {root:node++,C:[plant(d-1),plant(d-1),plant(d-1)]};}
function choose(v,H,p){
 if(!v.C)return p?[v.leaf]:[];
 const r=p+2*(H>>v.root&1);
 return v.C.flatMap((w,i)=>choose(w,H,+(i<r)));
}
function coeff(v,S){if(!v.C)return +S.includes(v.leaf);
 const r=v.C.reduce((a,w)=>a+coeff(w,S),0);
 if((r*(r-1)/2)%2)rec|=1<<v.root;return r%2;
}
let leaf=0,node=0,rec=0; const T=plant(3);
for(let h=0;h<2**node;h++)for(let p=0;p<2;p++){
 rec=0;const s=choose(T,h,p);if(coeff(T,s)!==p||rec!==h)throw Error('independent coefficient');
}
console.log({read,ternaryNodes:node,patterns:2**node});

```
