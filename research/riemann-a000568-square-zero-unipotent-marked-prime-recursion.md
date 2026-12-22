# Exact square-zero shear recursion for marked prime tournaments

**Proved** for odd finite fields F_p, elementary translations on dimension d, and one additional linear symmetry T=I+N with N²=0, rank r. Extends [common elementary/Heisenberg translation action](https://github.com/eliottcassidy2000/math/blob/edc685891a75cdb204592e03bbd4c3a3fbb60962/research/riemann-a000568-common-abelian-heisenberg-prime-tournament-intersection.md) and the all-group subgroup-interval recurrences of Gauss/Hadamard. Still marked labeled boards, not unmarked A000568.

Let B(d,r)=2^((p^(d-r)-1+(p^d-p^(d-r))/p)/2), since fixed nonzero vectors in ker N are singleton orbits and others have orbit length p; negation pairs them. P(d,r) counts prime invariant boards.

For a proper nonzero T-stable subspace K of dimension k, set c=rank(N|K), a=dim(K intersect im N), f=k-c-a, t=d-2r. Denote Gaussian binomials by [n choose j]_p (zero outside range). The number of such K with these parameters is exactly
    C(d,r;k,a,c) =
      [r choose c]_p [r-c choose a-c]_p [t choose f]_p
       * p^(f(r-a)+c(d-r-k+c)).
Use 0<=c<=a<=r and 0<=f<=t. The restriction has dimension k, rank c; quotient has dimension d-k, rank r-a.

Then the recursive prime count is
    P(d,r)=B(d,r) -
       sum_(1<=k<d, a,c) C(d,r;k,a,c) B(k,c) P(d-k,r-a).
The base is P(1,0)=B(1,0). No recursive state beyond dimension and square-zero rank is needed.

## Invariant-subspace count and decomposition

Split V=U⊕W⊕X with U=im N dimension r, W complement in ker N dimension t, and N:X→U isomorphism. Project K to X obtaining C0 dimension c, and let D=K∩ker N. Stability means N(C0)⊆D. Choose C0 in [r choose c] ways. E=D∩U, dim a, must contain N(C0), giving [r-c choose a-c]. The projection of D to W has dimension f, with [t choose f] choices. Lifting it to D costs p^(f(r-a)) graph maps to U/E. Finally lift C0 to K modulo D by a map C0→ker N/D, costing p^(c(d-r-k+c)). All choices are bijective and the quotient rank follows from im N/(K∩im N).

As in the regular-action prime module proof, the unique maximal proper module partition of a decomposable vertex-transitive tournament is given by the cosets of one maximal subgroup module. In the elementary action this is a vector subspace K; because the shear fixes zero it must preserve that unique module. Its internal tournament is arbitrary invariant under translations of K and the restricted N, while the quotient is prime invariant for the induced N. Conversely choosing such boards gives the lexicographic product, whose maximal proper modules are exactly these blocks. This proves the subtraction without inclusion-exclusion or a chain enumeration.

## Numerical checks

For p=3 the marked decomposition counts are
| d | r | total B | decomposable |
|---:|---:|---:|---:|
| 3 | 0 | 8192 | 416 |
| 3 | 1 | 128 | 56 |
| 4 | 0 | 1099511627776 | 1277440 |
| 4 | 1 | 4194304 | 36736 |
| 4 | 2 | 65536 | 1600 |
| 5 | 0 | 2^121 | 532163469246464 |
| 5 | 1 | 2^67 | 4398697994240 |
| 5 | 2 | 2^49 | 69294080 |

At p=5,d=3,r=1 the total is 4194304 and decomposable count 32704, agreeing with the explicit Heisenberg intersection. Independent literal row-reduced subspace enumeration at p=3,d<=5 and p=5,d<=4 verified all (k,a,c) counts: e.g. p=3,d=5 gives 2664,396,126 invariant subspaces at ranks 0,1,2; p=5,d=4 gives 1120,120,45. These verify the combinatorial factors, not a literal replay of astronomically many boards.

## Compact exact recurrence replay (JS)
```js
function calc(p,D){p=BigInt(p);
 const G=(n,k)=>{if(k<0||n<0||k>n)return 0n;let a=1n,b=1n;for(let j=0;j<k;j++){a*=p**BigInt(n-j)-1n;b*=p**BigInt(k-j)-1n;}return a/b};
 const B=(d,r)=>2n**((p**BigInt(d-r)-1n+(p**BigInt(d)-p**BigInt(d-r))/p)/2n);
 const P=new Map();
 for(let d=1;d<=D;d++)for(let r=0;r<=d/2;r++){let sum=0n;
  for(let k=1;k<d;k++)for(let c=0;c<=r;c++)for(let a=c;a<=r;a++){
   let f=k-c-a,t=d-2*r;if(f<0||f>t)continue;
   let ways=G(r,c)*G(r-c,a-c)*G(t,f)*p**BigInt(f*(r-a)+c*(d-r-k+c));
   if(ways)sum+=ways*B(k,c)*P.get(d-k+','+(r-a));
  } P.set(d+','+r,B(d,r)-sum);
 }
 return P;
}
if(calc(3,5).get('4,2')!==63936n||calc(5,3).get('3,1')!==4161600n)throw Error('check');
```

## Three archive bridges
- [Nilpotent graph Jordan shape](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/hadamard_graph_nilpotent_jordan_shape_probability_20261212.md) counts actual graphs after a Jordan mark is fixed; here rank fixes only the square-zero type, and subgroup incidence gives the transition.
- [All-rank Ferrers Palm quotients](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/riemann_ferrers_all_rank_palm_quotients_20261210.md) makes Gaussian-binomial dimension bias explicit before quotienting. Here the (c,a,f) dimensions retain the surviving image and the quotient image independently.
- [Automorphism-tower X gauge Jordan depth](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/nemenyi-automorphism-tower-x-gauge-norm-rank-by-jordan-depth.md) distinguishes image membership from mere fixedness; the two ranks c and r-a encode precisely that missing image mark across a module.

This answers a restricted marked recursion, not the universal unlabelled A000568 reader.
