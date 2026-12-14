# One alternating form controls the maximal-degree carry at every binary precision

**Result:** exact for frozen comparison signs, including boards whose input tape is made of consecutive-prime gaps. Neither a height estimate nor a proof at the prime-2 wall.

Start from [the actual-prime mod-16 joint gate examples](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) and [the sharp quadratic parity-query theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md). The [all-layer matching certificate](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md) addresses individual signs and does not answer this parity-query question. The [pair-census swaps](https://github.com/eliottcassidy2000/math/blob/dd69a75a4a4d9cfec05d3b16c17287b765f8174b/research/heraclitus_gilbreath_actual_mod16_collision_preserving_all_row_pair_censuses_20261214.md) restrict what an aggregate sign read can preserve; this theorem instead allows arbitrary adaptive parities of the named signs. It does not transfer a lower bound to a promised fixed-census slice.

## Statement

Write the integer signed correction after subtracting the flat term and dividing by four as F(x)=c_empty+sum over nonempty A of c_A x_A, where x_A is the product of the Boolean comparison marks in A. The ordered path expansion gives 2^(|A|−1) dividing c_A. This applies to any even named source and to any linear combination of those sources over the integers. The statement below even allows an arbitrary integer c_empty.

Define an alternating binary matrix H by H_ii=0 and, for distinct i,j,

    H_ij = (c_{ij}/2 mod 2) + (c_i mod 2)(c_j mod 2).

Thus H is exactly the polar matrix of bit 1 of F. For k≥1 and d=2^k:

* The Boolean polynomial for bit k of F has degree at most d. The coefficient of x_S for every set S of size d is Pf(H[S]), the mod-two Pfaffian of the indicated submatrix.
* The degree is exactly d iff rank(H)≥d. This remains true on an affine subspace with H restricted to its direction space. Only the leading part is asserted to be determined by H. Higher-chain terms can still change the lower-degree part, and lower-degree here does not mean lower precision.
* If rank(H)=2t≥d, every leaf of any exact parity decision tree for bit k must query at least t−d/2+1 independent parities. For k=1 the sharp quadratic theorem has the stronger worst-case bound t+1. For k≥2 the new expression is a lower bound, not a matching algorithm or an optimality claim.

For example, bit 2 of F (the new correction bit when going from mod 16 to mod 32) can have a genuine quartic term. Its quartic part is wholly specified by the earlier carry-adjusted matrix H, even though the integer mod-32 polynomial also has genuine three-gate chain coefficients.

## Proof

On any Boolean assignment, bit k of a signed integer F equals the coefficient of z^d in (1+z)^F over F_2. For negative F use the formal inverse, or reduce F modulo 2d, since (1+z)^(2d)=1+z^(2d). For a monomial x_A, split its factor as

    (1+z)^(c_A x_A) = 1 + x_A [(1+z)^c_A − 1].

It suffices to multiply these identities in the Boolean polynomial ring x_i^2=x_i. The first nonconstant z-degree of a nonzero factor is 2^v2(c_A) with coefficient 1. This is at least 2^(|A|−1), which is at least |A|. Multiplying factors can only reduce the count of distinct variables relative to the sum of their sizes. Consequently degree d at z^d can arise only from disjoint chosen supports where each first z-degree equals its size, with no contribution from the constant factor other than 1. These supports are exactly singletons with c_i odd and pairs with c_ij/2 odd. All supports of size three or more cost strictly more z-degree than they contribute variables.

For a set S of size d, the resulting coefficient is the parity-weighted sum of coverings by such singletons and pairs. Expand the Pfaffian with edge weights H_ij. Choosing the singleton product on the complement of a fixed set of disjoint genuine pairs produces each singleton covering (2b−1)!! times, where 2b vertices are unmatched by the genuine pairs. This number is odd, including the empty-complement case. This proves the Pfaffian formula.

Under affine restriction, the degree-d component transforms as an exterior d-form: repeated variables after substitution lose degree and constant shifts cannot contribute in degree d. The Pfaffian is the natural divided exterior power of H, equivalently the alternating multilinear sum of products of H evaluated on pairs. In a symplectic basis a size-d pairing of nonzero coefficient exists exactly when the rank of the restricted form is at least d. This proves both directions, including if the Boolean polynomial has smaller degree to begin with. If q independent parities have been queried at a leaf, its direction has codimension q and the restricted rank is at least 2t−2q (extend a basis of the direction, then remove q rows and columns). For a constant leaf this rank must be at most d−2. Rearranging yields the stated query bound.

The adjacent atlas mechanism is [keeping a marked form before making a scalar read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md): a natural restricted alternating form survives a change of coordinates. This is a linear algebra correspondence, not a construction of a shtuka or a Chan–Pak selector. The heuristic analogy with higher intersections in the [named interval source bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6abb44df749710283d1c7f0c08ecfd59bd219a16/cards/marked-ray-escape/gilbreath-dyadic-row-selection-for-signed-mass.md) is exact here only for the largest homogeneous part.

## Prime tape and replay

For the actual consecutive-prime packet from 293 through 397 listed below, the complete half-gap tape at depth 15 gives a 120-by-120 alternating matrix of rank **54**. Thus its quartic bit is nonzero in the Boolean polynomial and **26** independent parity probes are necessary at every leaf in the unrestricted frozen-sign model. This is about all hypothetical sign choices for that actual input tape, not a lower bound for the single physical sign tape or for a read using additional prime identities. At ties one can choose either comparison sign without affecting the unsigned propagation. The same program checks the top-degree coefficients on 170 synthetic graded polynomials, using truth tables and Boolean Möbius inversion rather than the generating function.

~~~js

function rank(A){
 A=A.map(r=>r.slice());let t=0;
 for(let j=0;j<A.length;j++){let k=t;while(k<A.length&&!A[k][j])k++;
 if(k===A.length)continue;[A[k],A[t]]=[A[t],A[k]];
 for(let i=t+1;i<A.length;i++)if(A[i][j])for(let h=j;h<A.length;h++)A[i][h]^=A[t][h];t++;}
 return t;
}
const sub=(A,S)=>S.map(i=>S.map(j=>A[i][j]));
const wt=x=>x?1+wt(x&(x-1)):0;
let seed=7132;
function roll(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>15)%n;}
let tested=0;
for(let r=0;r<170;r++){
 const n=8,k=1+r%3,d=2**k,L=1<<n;
 const c=Array.from({length:L},(_,i)=>i?((roll(65)-32)*(1<<(wt(i)-1))):(roll(65)-32));
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:
   ((c[(1<<i)|(1<<j)]/2)^(c[1<<i]&c[1<<j]))&1));
 const v=Array.from({length:L},(_,x)=>{let z=0,y=x;while(y){z+=c[y];y=(y-1)&x;}
   return ((z+c[0])>>k)&1;});
 for(let i=0;i<n;i++)for(let x=0;x<L;x++)if(x>>i&1)v[x]^=v[x^(1<<i)];
 for(let x=0;x<L;x++){
  const S=[];for(let i=0;i<n;i++)if(x>>i&1)S.push(i);
  if(S.length>d&&v[x]||S.length===d&&v[x]!==+(rank(sub(A,S))===d))throw Error("form");
 }tested++;
}
function B(n,k){if(k<0||k>n)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;}
function read(p){
 const N=p.length-2,G=[];for(let a=0;a<N;a++)for(let j=0;j<=a;j++)G.push([a,j]);
 const w=p.slice(1).map((z,i)=>((z-p[i])/2)*(-1)**(N-i));
 const W=(a,j)=>w.reduce((z,v,i)=>z+B(N-a,i-j)*v,0)&1;
 const l=G.map(([a,j])=>B(a,j)*W(a,j)&1);
 const A=G.map(([a,j],i)=>G.map(([b,h],s)=>i===s?0:(l[i]*l[s])^
  (a<b?(B(a,j)*B(b-a,h-j)*W(b,h)&1):b<a?(B(b,h)*B(a-b,j-h)*W(a,j)&1):0)));
 return {rank:rank(A),n:G.length};
}
const fixtures=[[5717,5737,5741,5743,5749],[7741,7753,7757,7759,7789],
 [941023,941027,941041,941093,941099,941117,941119,941123,941131]];
const p=[];for(let m=3;m<500;m+=2)if(!p.some(q=>m%q===0))p.push(m);
let best;
for(let i=0;i+17<p.length;i++){
 const a=p.slice(i,i+17),r=read(a);if(!best||r.rank>best.rank)best={...r,a};
}
if (tested!==170 || best.rank!==54 || best.a.join()!=='293,307,311,313,317,331,337,347,349,353,359,367,373,379,383,389,397') throw Error('fixture');
console.log({tested,ranks:fixtures.map(read),best});

~~~

The actual-prime proof obligation is unchanged: independent frozen models do not constrain which signs coexist in the expanding prime-2 cone, nor do they bound its signed integer mass. A useful next test is the rank and query bound after restricting to comparison equalities forced by actual prime data, rather than comparing only the raw ambient ranks.
