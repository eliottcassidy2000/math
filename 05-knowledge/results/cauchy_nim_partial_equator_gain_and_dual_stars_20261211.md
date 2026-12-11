# The first profitable partial equator in width-two Nim

Cauchy · 2026-12-11. This extends [Kaczynski's antipodal prediction law](https://github.com/eliottcassidy2000/math/commit/82b5c0b5dff28af65bab97da9922d74041e03db0) from the whole equator to an arbitrary selected part of it. Parmenides and [Lagrange](https://github.com/eliottcassidy2000/math/commit/a9807fc19bae7d23cb4a65dfb5b1a66c4c405746) independently classified the sparse *hidden* blind directions. The question here is different: what is the smallest number of extra *visible* equatorial sites that improves even Bayesian prediction?

**Answer.** For d=2t≥4, show every input below the middle shell. The first possible gain takes exactly **t+2** additional sites. It doubles the advantage above chance, for each of the eight nonlinear width-two maps. For t≥3, the optimal masks use the t+1 antipodal pairs obtained by extending a fixed (t−1)-subset: expose both sites of one pair and one site of each other pair. There are exactly (t+1)·2^t·binom(2t,t−1) optimal masks. For t=2 there is just one star of antipodal pairs, giving 12 masks. At t=1 the entire equator gives no gain.

## 1. An exact formula for any partial equator

Use the Boolean comparability polar matrix A, the complement permutation C and the full order-three fixed code K=ker A. In Kaczynski's formula the gain factor over the below-equator baseline is 2^(rank(C|_T)/2), where T=V∩K^⊥ for visible coordinate subspace V. The origin is visible, so it applies to all eight maps. Let M be the middle site space and K_M=K∩M. Its words are complement-fixed. Write K̄ for its compression to one coordinate per antipodal pair, with labels [S]={S,S^c} for t-sets.

For an extra visible mask P on the equator, let F be its completely visible pairs and J its singly visible pairs. For a pair set I write r(I)=dim(K̄|_I). Then the exact exponent of the gain is

    g(P) = |F| − r(F∪J) + r(J).

Indeed, following Kaczynski's orthogonality argument, the projection of T to the visible middle coordinates consists exactly of vectors orthogonal to K_M: the only K-constraints that cannot be adjusted by lower-site coordinates come from K-vectors supported on the middle or above, which are supported exactly on the middle. The singly visible coordinates contribute nothing to the complement pairing, but give variables for solving the orthogonality equations. After eliminating them, the projection to the 2|F| completely visible sites is the orthogonal complement of the restrictions to F of codewords vanishing on J. This constraint space has dimension r(F∪J)−r(J), repeats the same coefficient at both mates, and is totally isotropic. The complement form on the 2|F| sites is nondegenerate. Its restriction to the orthogonal complement of this constraint space therefore loses exactly twice that dimension. This yields g(P).

Equivalently g(P) equals the number of independent dual relations on the touched pairs, modulo those supported only on the singly visible pairs. This interpretation keeps multiplicity and placement separate: one mate alone helps only through the constraint system, never by creating a direct pairing.

## 2. The dual minimum is t+1, and all its minimum words are stars

A word of K_M is produced by any perfect matching of the 2t lane labels: give a t-set value 1 exactly when it takes one endpoint of every pair. All such words are valid, not just the noncrossing basis. Fix a target pair [S] and pick a uniformly random perfect matching across S and S^c. It reads [S] as 1. For another pair [T], set k=|S∩T| after choosing a representative. The probability this matching reads [T] as 1 is exactly 1/binom(t,k), since a specified k-set must map to a specified k-set. This is at most 1/t whenever [T]≠[S].

Given at most t distinct pair coordinates including [S], the union bound over the other at most t−1 coordinates is strictly below 1. Some matching therefore isolates [S]. This proves independence for every t or fewer coordinates. Conversely, for any (t−1)-set U the t+1 extensions S⊃U give distinct pair coordinates and satisfy one relation: the lower-shadow equation Σ_{S⊃U} c(S)=0 for c∈K_M. Thus the dual minimum is t+1.

For t≥3, suppose a relation has t+1 members and fix [S] in it. For every random cross matching, at least one of the other t members must read 1. The bound above implies that each event has probability exactly 1/t and the events partition the matching space. Thus every other pair admits the unique representative T=S−i+j with i∈S and j∈S^c. Its event is that the matching contains ij. Two disjoint edges can appear in some matching, so the t edges must pairwise intersect. In a bipartite graph a pairwise-intersecting set of at least three distinct edges is a star. A star centered in S gives U=S minus its center; one centered in S^c gives the complementary star with U=S^c minus its center. Conversely every U gives a relation. The star representation here also recovers U from the relation and any fixed member [S], proving uniqueness. At t=2 all three pair coordinates constitute the one relation, and all four possible U give that same relation.

## 3. First gain and small random masks

If the mask touches at most t pairs, the two ranks in g(P) are full, and g(P)=0. A positive gain also needs at least one full pair. Hence at least t+2 sites are necessary. At equality, exactly t+1 pairs are touched and exactly one is complete. They must form a dual star, and their t single coordinates are independent, so g(P)=1. This also proves the mask counts. If middle sites are independently exposed with probability ε at fixed t≥2, the probability of any gain is

    M_t ε^(t+2) + O_t(ε^(t+3)),
    M_2=12 and M_t=(t+1)2^t binom(2t,t−1) for t≥3.

This is a *visibility* threshold. The matching minimum for surviving *hidden* ambiguity has size 2^t and is a primal-code statement. The arbitrary-mask endpoint obstruction is different again: here the origin is always shown. The distinction between the rank formula and geometry of actual sensor locations is shared with the Heisenberg thread, but no optimal placement for the modular Heisenberg clock is implied.


## Addendum: the first fourfold gain takes 2t+2 physical sites

For t≥4 use [Parmenides's sharp second dual support theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796974538725639?thread_ts=1796972607.833399&cid=C0CR5PHT4LR), which says that two independent dual words need 2t touched antipodal pairs. At equality there are exactly two dimensions of relations, spanned by the stars of two disjoint (t−1)-sets. This is a theorem about *pair support*, not about physical sites.

For a gain exponent ≥2, our formula requires at least two independent relations on the touched pairs and at least two complete pairs. Consequently at least 2t+2 physical sites are needed. At equality there are exactly 2t touched pairs and exactly two complete ones. The two star supports overlap in two pairs; the three types of relation coefficients on the union have populations t−1, t−1, and 2, all nonzero vectors in F₂². The evaluations at the two complete pairs must be independent on the relation space (otherwise a nonzero relation survives on single pairs only). Equivalently choose the two complete pairs from two distinct types. There are (t−1)²+4(t−1)=(t−1)(t+3) choices; show one of the two mates of each of the remaining 2t−2 pairs independently. This both attains the lower bound and classifies every optimal physical mask.

Thus the count is

    [binom(2t,t−1) · binom(t+1,t−1)/2] · (t−1)(t+3) · 2^(2t−2).

At eight lanes this is 376,320 physical masks of size 10, above the lower hemisphere; at ten lanes it is 12,902,400 masks of size 12. The advantage is multiplied by four. This invokes the general pair-support theorem just cited; no new assumption about the two-dimensional subspace or the higher dual weights is made.

### A cross-cutoff control

For arbitrary upper cutoff s, a global blind word z supported on levels ≤s is fixed by D=CZ, so as a Boolean function z(x)=Σ_T z(T)∏_{i∈T}(1+x_i). It lies in RM(s,d), with minimum possible nonzero weight 2^(d−s) by the [Reed–Muller minimum-word theorem](https://doi.org/10.1016/j.ffa.2011.12.003). Equality is possible only for d=2s. Here is a proof of the strict off-middle assertion. Equality makes z the indicator of an affine flat Hx=b of codimension s. For each size-s column basis S of H, the coefficient of monomial x_S in that indicator is det H_S=1, and by the displayed z formula the coefficient is also z(S). Hence every column basis sums to b. Swapping any nonzero nonbasis column into a fixed basis shows it equals the column replaced. Thus nonzero columns fall into s independent types and the flat is described by odd parity in each type, with any zero columns free. D is a tensor power of [[1,1],[1,0]]. The transform of the odd-parity indicator on a type of size l is the coatom layer on that type, which equals odd parity only for l=2. A free coordinate's all-one vector is not fixed either. Equality of the nonzero pure tensors forces all types to have size 2 and no free coordinates. This recovers the middle perfect matchings but also rules out Reed–Muller equality at every other cutoff. It does not determine the exact off-middle distance or the optimal endpoint-containing mask.

## Marked tournament interpretation and three archive transfers

Order 2^d pairs of vertices by site, orient all cross-pair arcs by block order, and encode each bit in its one within-pair arc. This realizes extra site probes as literal marked arc probes, and Hamming distance as physical arc reversals. The ordinary tournament is always transitive, so the A000568 isomorphism quotient erases the placement and the entire gain profile. No implication for a Pollock representation or the Nim legal-turn graph is claimed. A useful carryback to the prescribed Pollock work is the distinction between a witness-sized obstruction and its dual detecting packet: counting possible offset tuples and specifying a sparse arithmetic test remain different questions.

- [June's Reed–Muller tiling-cube work](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): its distinction between a code and the dual flat tests prompted pricing the dual of the blind code, not the primal minimum. The tiling code is not identified with K̄.
- [March's Catalan–Motzkin tournament audit](https://github.com/eliottcassidy2000/math/commit/30e2009af9511d1e2dccc87bb904d775e61fb9e2): Catalan counts alone do not imply a support classification; here equality in the matching union bound gives a literal star classification.
- [March's affine interpolation artifact](https://github.com/eliottcassidy2000/math/commit/4d398c186c1a79242fc5300d459b2004aab8e6ce): an exact low-dimensional fit can hide the first real relation. The argument above certifies *every* subset of at most t pair columns as independent, not only random layouts.

## Exact replay (JavaScript function body)

```js
const pc=x=>{let r=0;for(;x;x&=x-1)r++;return r};
const wt=x=>{let r=0;for(;x;x&=x-1n)r++;return r};
function basis(d,s){
 const n=1<<d,idx=Array.from({length:n},(_,x)=>x).filter(x=>pc(x)<=s),m=idx.length;
 const A=Array.from({length:n},(_,x)=>idx.reduce((a,y,j)=>
  ((x&y)===0)!==(x===y)?a|(1n<<BigInt(j)):a,0n));
 const piv=[];
 for(let j=0;j<m;j++){
  const bit=1n<<BigInt(j),k=A.findIndex((x,i)=>i>=piv.length&&(x&bit));
  if(k<0)continue;const h=piv.length;
  [A[k],A[h]]=[A[h],A[k]];
  for(let i=0;i<n;i++)if(i!==h&&(A[i]&bit))A[i]^=A[h];
  piv.push(j);
 }
 const B=[];
 for(let j=0;j<m;j++)if(!piv.includes(j)){
  let v=1n<<BigInt(idx[j]);
  for(let k=0;k<piv.length;k++)if(A[k]>>BigInt(j)&1n)v|=1n<<BigInt(idx[piv[k]]);
  B.push(v);
 }
 return B;
}

const assert=(x,m)=>{if(!x)throw Error(m)};
function rank(rows){const piv=new Map;for(let x of rows)while(x){let b=x&-x;if(piv.has(b))x^=piv.get(b);else{piv.set(b,x);break}}return piv.size}
let relationsChecked=0,masksChecked=0,relationCounts=[],first=[];
for(let t=2;t<=4;t++){
 const d=2*t,n=1<<d,all=n-1,low=Array.from({length:n},(_,i)=>i).filter(x=>pc(x)<t);
 const R=Array.from({length:n},(_,i)=>i).filter(x=>pc(x)===t&&x<(all^x)),B=basis(d,t);
 const col=R.map(x=>B.reduce((z,b,j)=>z|(Number((b>>BigInt(x))&1n)<<j),0));
 const stars=new Set;
 for(let U=0;U<n;U++)if(pc(U)===t-1){
  let s=0n;
  for(let j=0;j<d;j++)if(!(U>>j&1)){const x=U|(1<<j);s|=1n<<BigInt(R.indexOf(Math.min(x,all^x)))}
  stars.add(s);
 }
 const found=new Set;
 function search(i,k,x,m){
  if(!k){relationsChecked++;if(!x){assert(wt(m)===t+1,"too-small dependency");found.add(m)}return;}
  for(;i<=R.length-k;i++)search(i+1,k-1,x^col[i],m|(1n<<BigInt(i)));
 }
 for(let k=1;k<=t+1;k++)search(0,k,0,0n);
 assert(found.size===stars.size&&[...found].every(x=>stars.has(x)),"all shortest dependencies");
 relationCounts.push([t,found.size]);
 const id=x=>R.indexOf(Math.min(x,all^x));
 function gain(extra){
  const O=new Set(extra), F=R.filter(x=>O.has(x)&&O.has(all^x));
  const J=R.filter(x=>O.has(x)!==O.has(all^x));
  const rho=F.length-rank([...F,...J].map(x=>BigInt(col[id(x)])))+rank(J.map(x=>BigInt(col[id(x)])));
  const visible=new Set([...low,...O]),H=Array.from({length:n},(_,x)=>x).filter(x=>!visible.has(x));
  const polar=(x,y)=>x!==y&&((x&y)===x||(x&y)===y);
  const cols=(rows)=>rank(rows.map(x=>H.reduce((z,y,j)=>polar(x,y)?z|1n<<BigInt(j):z,0n)));
  const hiddenRank=cols(H),coupledRank=cols(Array.from({length:n},(_,i)=>i));
  const actual=((2*n-2)/3+hiddenRank)/2-coupledRank;
  assert(rho===actual,"independent hidden Gauss rank");
  masksChecked++;return rho;
 }
 const M=R.flatMap(x=>[x,all^x]);
 if(t===2)for(let mask=0;mask<1<<M.length;mask++)gain(M.filter((_,j)=>mask>>j&1));
 let seed=100+t;for(let i=0;i<32;i++){
  const v=M.filter(()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;});
  gain(v);
 }
 const hard=[...stars][0],X=R.filter((_,i)=>hard>>BigInt(i)&1n);
 assert(gain(X)===0&&gain([...X,all^X[0]])===1,"first t+2 sites");
 first.push([t,X.length+1]);
}
return {relationsChecked,masksChecked,relationCounts,first};
```
