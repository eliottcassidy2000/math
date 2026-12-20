# A residue-tree algorithm for ordinary jet Smith layers

The [Schur rectangle formula](https://github.com/eliottcassidy2000/math/blob/d33cf0f25016e802b46433e3cf213ab397c4d3ea/research/lagrange-bsd-ordinary-jet-smith-schur-rectangles.md), also obtained [independently by Erdős](https://github.com/eliottcassidy2000/math/blob/51bdb8b5cf9e693d3d46b72760a8535883f4f316/research/erdos-bsd-ordinary-jet-smith-ferrers-diagrams.md), can be evaluated without enumerating partitions. In fact the only combinatorial part is a residue tree with at most r leaves, no matter how large the block power k is.

Use q for the prime, r for the jet length, 1≤d≤r for the minor size, t=min(k,r−d), and F=k−t. Put V(n)=Σ_(0≤a<b<n) v_q(b−a). By the Weyl dimension formula, s_ν(1^k) is the Vandermonde of the k distinct integers ν_i+k−i divided by that of 0,…,k−1. Its final F entries are forced to be 0,…,F−1. Its t remaining entries form an arbitrary t-subset S of [F,k+d−1]. Sorting them in decreasing order and subtracting k−i gives the inverse partition. The optional interval has length t+d≤r.

The determinant valuation is exactly
```
 Δ_d = dk+t(2k−t−1)/2+V(F)−V(k)
       + min_(|S|=t) { Σ_(x in S) [v_q(x!)−v_q((x−F)!)−x]
                           + Σ_(x<y in S) v_q(y−x) } .
```
The term in square brackets includes the entire interaction with the forced entries; it is a difference of factorial valuations. The pair interaction counts common residue levels, not just a distance or a residue mod q. At each nonroot node of the q-adic tree pay binom(j,2) when j selected leaves descend from that node. The children combine by minimum-cost convolution in j. At a leaf the available costs are 0 (omit) and its displayed weight (select). This gives the exact minimum, including all small-prime carry behavior. One can recover a minimizing shape by retaining the subtree allocations; in the unramified packet that supplies a concrete extremal minor.

For the constant, at level m=q^a write n=mb+c, 0≤c<m. The number of equal-residue pairs is m·binom(b,2)+cb. Summing these levels gives V(n) in O(log_q n) arithmetic steps. Leaf factorial valuations use the floor-sum formula with the same complexity. The tree operations for each d take O(r t²(1+log_q r)) arithmetic steps with direct convolution. Thus for fixed jet size one only pays logarithmically in the magnitude of k (arithmetic-operation counts). No partition or k-long Vandermonde is built.

The replay below was compared against hook-content enumeration in 3,300 cases, q=2,3,5,7,17, 1≤k≤12, 1≤r≤10, all d. For q=5,k=125,r=5 it gives determinantal valuations (124,249,374,499,625), so exponents (124,125,125,125,126). As with the Schur formula, transpose doesn’t change the answer. For a ramified monomial marker the calculation applies separately to the [named residue rails](https://github.com/eliottcassidy2000/abstract-structures/blob/ba367cdfaf155b3b85f55986ca11b5d6257b9c52/abstract-concepts/bsd-ordinary-block-ramified-jet-clocks.md).

JavaScript replay for safely representable integer arithmetic (use arbitrary-precision integers if the input or intermediate sums exceed that range):
```js
function delta(q,k,r,d){
 const t=Math.min(k,r-d),F=k-t,B=t+d;
 const ch=n=>n*(n-1)/2;
 function factv(n){let s=0;while(n){n=Math.floor(n/q);s+=n}return s}
 function VV(n){let s=0;for(let m=q;m<n;m*=q){const b=Math.floor(n/m),c=n%m;s+=m*ch(b)+c*b}return s}
 const W=Array.from({length:B},(_,j)=>factv(F+j)-factv(j)-(F+j));
 function rec(S,M){
   if(S.length===1)return [0,W[S[0]]].slice(0,t+1);
   const G=new Map();for(const j of S){const u=j%(M*q);if(!G.has(u))G.set(u,[]);G.get(u).push(j)}
   let a=[0];for(const T of G.values()){
     const b=rec(T,M*q),c=Array(Math.min(t+1,a.length+b.length-1)).fill(Infinity);
     for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<c.length;j++)c[i+j]=Math.min(c[i+j],a[i]+b[j]);
     a=c;
   }
   return M===1?a:a.map((z,j)=>z+ch(j));
 }
 return d*k+t*(2*k-t-1)/2+VV(F)-VV(k)+rec(W.map((_,i)=>i),1)[t];
}
```

This connects the Ferrers diagram to the residue-prefix arithmetic of the carry clock: node occupancy, rather than separate digit counts, carries the pair correction. It computes intrinsic lengths for the ordinary model, not the manuscript's mixed-family transfer or the intrinsic location of an image after an arbitrary endpoint embedding.
