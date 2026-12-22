# Exact binary embedding dimension and every minimum lift of the guarded phase metric

Use [Weil's exact unrestricted flip distance](https://github.com/eliottcassidy2000/math/commit/67c87b6933076b6ba08aa0d6bfaf57d5a9041f27) for the [cyclic 14-edge physical packets](https://github.com/eliottcassidy2000/math/commit/b28387e961e937e91d2ad0984decb7473895b50c). The result here is a theorem about this metric, whether or not the carrier is used. For n>=5, on x∈{−1,1}^n let
d(x,y)=14 #{i:x_i≠y_i}+2 #{i:x_i x_(i+1)≠y_i y_(i+1)}.
This is 14k+4b in Weil's notation. The actual physical family is available for n>=10. This result is not a repair of the general #151 anchor.

## Sharp dimension
It embeds into a binary Hamming cube by repeating each single bit fourteen times and each adjacent product twice, for 16n coordinates. For independent uniform phases, E[d]=8n. In an arbitrary m-coordinate binary embedding each coordinate disagrees with probability 2p(1-p)<=1/2. Thus m>=16n. At equality every output coordinate is balanced, and the endpoint distance matrix cannot be represented exactly with only its 14n physical edge coordinates. The needed extra 2n marks are independent of how the detour is implemented.

## Classification of every minimum embedding
Up to coordinate permutation and sign-complement, the architectures are exactly cyclic ternary words m_i∈{0,1,2}, with m_i+m_(i+1)<=2. They encode the number of full local Hadamard trades at each center, as follows.

Write characters P_i=x_i and Q_i=x_i x_(i+1), and convert every output bit to a sign f_j. At minimal dimension the Gram identity is
  sum_j f_j(x)f_j(y)=14 sum_i P_i(x)P_i(y)+2 sum_i Q_i(x)Q_i(y).
Every f_j is in the span of these 2n characters by positivity of the rank-one terms: any vector perpendicular to the span lies in the nullspace of the Gram matrix, hence is orthogonal to every f_j. All characters are distinct for n>=5.

Classify balanced Boolean signs f=sum_i a_i P_i+sum_i b_i Q_i, f²=1. For two disjoint nonzero edge coefficients b_i,b_j, the quartic Fourier coefficient on their four endpoints equals 2b_i b_j: an alternative matching of two cycle edges on those endpoints would require a 4-cycle, absent for n>=5. Contradiction. Nonzero edge coefficients therefore form a pairwise intersecting set, at most two adjacent edges. If none exist, the products a_i a_j must vanish for i≠j, so f is just a signed character. With one edge, every singleton coefficient outside its two endpoints vanishes by the corresponding cubic Fourier coefficient. Writing f=ax+by+cxy, comparing coefficients of f² gives ab=ac=bc=0. Again only one signed character.

For two adjacent edges nonzero, the same cubic test eliminates singletons outside the three positions. Write the three signs x,y,z, and f=ax+by+cz+dxy+eyz with d,e≠0. From f²=1 get
  bd=be=0, ad+ce=0, ac+de=0, ae+cd=0.
Thus b=0; a,c nonzero; e=rd, c=−ra for r=±1, then |a|=|d|=1/2. Up to overall sign these are the four multiplexers
  f_(r,t)=(x-rz+txy+rt yz)/2, r,t∈{−1,1}.
For each middle sign y this selects a signed x or z; it is indeed Boolean. Their coefficient vectors on (P_(i−1),P_(i+1),Q_(i−1),Q_i) are four orthonormal rows of a normalized Hadamard matrix.

Distinct centers' four-character supports overlap in at most one character: adjacent centers share one Q, centers at cycle-distance two share one P, others none. Thus each off-diagonal coefficient of their local Gram matrix can be canceled only by the other multiplexers at the same center. The four multiplicities must be equal, since the 4×4 orthogonal Hadamard matrix has every entry magnitude 1/2 and a diagonal Gram in the character basis then has equal diagonal entries. Equivalently the three nonconstant Hadamard sums of multiplicities vanish. Write their common multiplicity m_i.

A full quartet replaces one copy of each of its four characters, preserving the metric. Edge Q_i has two copies available, so m_i+m_(i+1)<=2; singleton P_i has fourteen copies available, so m_(i−1)+m_(i+1)<=14, automatic. Every valid m gives an embedding by these trades, and distinct m give distinct coordinate multisets (named input phases). All minimum embeddings have thus been classified. This is an isometric endpoint code, not a claim that intermediate physical flip paths embed in the same cube.

## Unexpected real cyclotomic clock

The number of architectures, without identifying rotations of the named phase cycle, is tr(A^n), where A has entry 1 precisely for adjacent ternary multiplicities summing to at most two:
  A=[[1,1,1],[1,1,0],[1,0,0]].
Its characteristic polynomial is λ³−2λ²−λ+1. After λ=w+1 this is w³+w²−2w−1, the real cyclotomic cubic of conductor seven. Therefore the count is
  sum_(j=1)^3 (1+2 cos(2πj/7))^n.
It obeys S_n=2S_(n−1)+S_(n−2)−S_(n−3), with S_0=3,S_1=2,S_2=6. For the abstract metric at n=5..12: 57,129,289,650,1460,3281,7372,16565. At the first actual physical carrier size n=10 there are exactly 3281 minimum coordinate architectures. The formal n=5 count 57 is a numerical echo of the Moore degree, not evidence of a Moore graph.

Replayed direct enumeration for n=5..12 and all signs of the multiplexer:
```js
const S=[3,2,6];for(let n=3;n<=12;n++)S[n]=2*S[n-1]+S[n-2]-S[n-3];
for(let n=5;n<=12;n++){
 let count=0;function dfs(a){if(a.length===n){if(a[0]+a[n-1]<=2)count++;return;}
 for(let j=0;j<=2;j++)if(!a.length||a.at(-1)+j<=2)dfs([...a,j]);}
 dfs([]);if(count!==S[n])throw Error("count");
}
for(let x of [-1,1])for(let y of [-1,1])for(let z of [-1,1])
for(let r of [-1,1])for(let t of [-1,1])
if(Math.abs((x-r*z+t*x*y+r*t*y*z)/2)!==1)throw Error("mux");
```

Three archive roots, now actual mechanisms:
- [May Zeckendorf nonconsecutivity and Lucas cycle pairing](https://github.com/eliottcassidy2000/math/commit/bf43e53e41a80db15bc8dc49950ab2098aaefad5) used binary neighbor exclusion; the exact replacement is a three-state capacity-two neighbor rule.
- [March helical Simplicial Rédei and ternary transfer](https://github.com/eliottcassidy2000/math/commit/4f7305781218386182a680f7e11c0bd2b45408a9) uses cubic transfer polynomials; here the three roots are all real and explicitly cyclotomic, rather than a complex tribonacci helix.
- [June heptagon Joukowski cap/dip](https://github.com/eliottcassidy2000/math/commit/77e7be0c1ffc57a6be10151399d67260ed19af1a) already identified the exact cubic w³+w²−2w−1. It returns here from a wholly different optimization, shifted by one, with the entire embedding census governed by it.
