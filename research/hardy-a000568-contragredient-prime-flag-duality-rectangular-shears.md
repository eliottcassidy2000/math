# Contragradient duality of marked tournament prime-factor flags, and full rectangular shears

2026-12-22. Extends [Gauss's chart-dependent shear ladder](https://app.slack.com/archives/C0CR5PHT4LR/p1797915265377029), [Parmenides's full one-center shear recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/743301ecab04acf8f3dc6d04179cb36a0de138b6/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md), and [Hadamard's minimum-strong-module recursion](https://github.com/eliottcassidy2000/math/blob/a371f3a2fc86f95ef703bbd0ae7c02422137dcfa/research/hadamard-a000568-odd-regular-prime-module-recursion-order-p4.md). In particular it provides a general explanation of exact equal counts between different central-dimension and shear-kernel charts. All counts are marked, not unlabelled A000568.

## Universal duality theorem

Let V be an F_p vector space, p odd, and G an odd-order linear group on V. Count translation-invariant tournaments on V that are also invariant under G. Under the contragredient action on V*, the entire distribution of prime-factor chain length is identical, including the number of prime boards. In fact corresponding stable-subspace intervals have the exact same ordered factor counts with the order of layers reversed.

**Proof.** In a stable subquotient W/U, an invariant tournament is an odd sign function on nonzero difference-orbits. Odd order prevents an orbit from containing both v and −v. Burnside counts its orbits by fixed dimensions. A linear map and its inverse transpose have equal fixed dimension, so the entire-board count B(U,W) is unchanged under the interval reversal (U,W)->(W^⊥,U^⊥). This also holds at the zero interval with B(U,U)=1.

Use the finite incidence algebra of stable subspaces. Write P(U,W) for the prime board count on a positive-dimensional subquotient, P(U,U)=0. The unique maximal proper strong module of each decomposable transitive-action board gives

    B(U,W)=P(U,W)+Σ_(U<K<W) B(U,K) P(K,W).

This is Gauss's and Parmenides's maximal-module recursion expressed as B*(I−P)=I, where convolution sums over the intermediate stable subspace. The diagonal is the identity, and all objects act on a finite poset. Hence P=I−B^-1; the inverse on the other side gives the minimal-strong-module recursion too. Annihilator reverses convolution order, so the inverse of the reversed B is the reversed inverse. Therefore P(U,W)=P_dual(W^⊥,U^⊥). Finally the polynomial-valued incidence function (I−zP)^-1 enumerates all chains with one prime-factor count per interval and one z per factor. For an odd transitive action every quotient is itself vertex-transitive; it cannot be nontrivially transitive as a tournament, and prime factors have non-singleton size. Canonical strong-module decomposition therefore makes the flagged chain enumeration exact. Reversing all intervals reverses the order of factors without changing total weight or chain length. This proves equality of all ordered factor-length words after reversing the words, and equality for the depth histogram. No physical isomorphism of the two actions or of their boards is asserted.

## Full rectangular shear law

Let V=X⊕Y⊕Z of dimensions a,b,c. Allow every translation and every shear (x,y,z)->(x,y,z+f(y)) with f∈Hom(Y,Z). Write B(a,b,c) for total fixed boards, P(a,b,c) for prime count. Then

    B(a,b,c)=2^((p^(a+b)+(p^c−1)p^a−1)/2).

Indeed every y=0 difference is fixed and every y≠0 difference has one free Z-orbit (independent of z); pair nonzero orbits with negatives. The dual action is the same full shear family after exchanging Y and Z. Consequently **P(a,b,c)=P(a,c,b)** exactly, and the full prime-factor-depth distribution has the same symmetry. This is stronger than an equal elementwise cycle index. In particular the 81-vertex two-central-coordinate calculation and the dual one-center two-shear-direction calculation agree (48,384 prime out of 65,536). This includes the [central-extension revival at 81](https://github.com/eliottcassidy2000/math/blob/84e2328dbe6c958820c17545f1a6fd946f3ee17e/research/hadamard-a000568-biregular-center-extension-revives-prime-boards.md).

There is a literal common-regular-action model in the range a≥bc: identify bc coordinates of X with a c×b matrix A and use the remaining coordinates as a spare elementary factor. The group product is (x,y,z)(x',y',z')=(x+x',y+y',z+Ay'), with A from x. Its left translations together with elementary translations generate exactly the full rectangular shears. For odd p this class-two group has exponent p, so the two separate regular actions have identical elementwise cycle inventories. For a<bc the stated linear-action count still holds; this particular two-regular-action realization is not asserted.

Set B0(s)=2^((p^s−1)/2) and P0(s) by the elementary Gaussian-binomial recursion. Denote Gaussian binomials by [n k]. For b=0 or c=0 one has P=P0(a+b+c). Otherwise use the following two families for the maximal-module subtraction.

* K lies within X⊕Z, dimension i+j, where j=dim(K∩Z) and i is its X projection dimension. Excluding (i,j)=(0,0), multiplicity [a i][c j]p^((c−j)i), inside elementary B0(i+j), quotient P(a−i,b,c−j).
* K has nonzero Y projection of dimension j≥1 and hence contains all Z. Its X intersection modulo Z has dimension i. Excluding (i,j)=(a,b), multiplicity [a i][b j]p^((a−i)j), inside B(i,j,c), quotient P0(a+b−i−j).

These are disjoint exhaustive families, because every nonzero Y vector is moved by all linear forms into the whole Z. The graph-of-linear-map counts give the Gaussian factors. Subtract the two sums from B to obtain the exact three-parameter recursion. In the first family, restriction is elementary and quotient still has every projected shear; in the second, quotient is elementary and restriction realizes every linear map on the projected Y subspace into Z.

## A central-line / quotient-hyperplane phase transition

Fix odd p and positive b,c. Let a grow without bound. The dominant nonprime term changes according to the smaller of b and c, with a tie at equality:

    (B−P)/B ~ A_(b,c) · 2^(−(p−1)(p^(a+min(b,c)−1)−1)/2),
    A_(b,c)=[min(b,c) 1] if b≠c; 2[b 1] if b=c.

When c<b, the winning submodules are lines of Z. Each gives B0(1) P(a,b,c−1). When b<c, duality gives the winning submodules X⊕Z⊕Y0 with Y0 a hyperplane in Y, each giving B(a,b−1,c) P0(1). They are distinct at the tie. Thus the center-line heuristic literally becomes a quotient-hyperplane heuristic in the dual chart.

For completeness, compare the exponents of every summand allowing B instead of P. Divide their doubled exponent by p^a (constant terms vanish as a grows). The total coefficient is p^b+p^c−1. In the first family the expression before scaling is p^(i+j)+p^(a−i+b)+(p^(c−j)−1)p^(a−i)−2, convex as a function of i (sum of positive multiples of p^i and p^(−i)). At i=0 the largest allowed coefficient occurs at j=1 (central lines), namely p^b+p^(c−1)−1. For i≥1 compare endpoints i=1,a. The i=1 coefficient is at most (p^b+p^c−1)/p, strictly below both leading choices except a possible boundary b=c=1 where it is still strictly smaller. At i=a the largest coefficient is p^c, attained only for j=c; it is lower than p^(b−1)+p^c−1 unless b=1, in which case this is the winning Y-hyperplane (Y0=0). The second family's doubled exponent is p^i(p^j+p^c−1)+p^(a+b−i−j)−2. For 1≤j≤b−1 its max leading coefficient at i=a is p^(b−1)+p^c−1, only j=b−1 attaining; i=0 gives at most p^(b−1). For j=b and i≤a−1 the endpoints have smaller coefficients. All nonleading endpoints are separated by a positive constant depending only on p,b,c; convexity and the discrete indices give the same exponential gap for their interiors. Subspace multiplicities are at most p^O((a+b+c)^2), negligible against an exponent gap Ω(p^a). Both leading quotients are asymptotically prime by the identical upper comparison (or elementary recurrence when no shear survives). This proves the stated asymptotic, including the factor of two. It is a fixed-b,c, growing-a result; no uniform statement in growing b,c is needed.

## Reproducible computations

p=3 examples:

| (a,b,c) | total | prime |
|---|---:|---:|
|1,1,1|128|72|
|1,1,2 and 1,2,1|65536|48384|
|1,1,3 and 1,3,1|8796093022208|6597068395392|
|1,2,2|33554432|32514048|
|2,1,2 and 2,2,1|562949953421312|560750891668992|
|2,2,2|75557863725914323419136|75557854718710339239936|

The 81-vertex cases were also independently replayed by literal difference-bit assignment: enumerate all 212 subspaces, retain their stable proper subspaces, and derive module equalities directly from differences v and v+k for v outside K. All 65,536 invariant boards evaluated, giving 48,384 prime in each case. Stable maximal modules suffice for detecting every nonprime board as above. The 27-vertex controls (1,1,1) and (0,1,2) give 72 and 0 prime.

```js
function solver(p){const q=(n,k)=>{if(k<0||k>n)return 0n;let a=1n,b=1n;for(let i=0;i<k;i++){a*=p**BigInt(n-i)-1n;b*=p**BigInt(k-i)-1n}return a/b},B0=n=>2n**((p**BigInt(n)-1n)/2n),memo0=new Map([[0,1n]]);
function P0(n){if(memo0.has(n))return memo0.get(n);let x=B0(n);for(let i=1;i<n;i++)x-=q(n,i)*B0(i)*P0(n-i);memo0.set(n,x);return x}
const B=(a,b,c)=>2n**((p**BigInt(a+b)+(p**BigInt(c)-1n)*p**BigInt(a)-1n)/2n),memo=new Map();
function P(a,b,c){if(b===0||c===0)return P0(a+b+c);let k=[a,b,c].join();if(memo.has(k))return memo.get(k);let x=B(a,b,c);
 for(let i=0;i<=a;i++)for(let j=0;j<=c;j++){if(i+j===0)continue;x-=q(a,i)*q(c,j)*p**BigInt((c-j)*i)*B0(i+j)*P(a-i,b,c-j)}
 for(let i=0;i<=a;i++)for(let j=1;j<=b;j++){if(i===a&&j===b)continue;x-=q(a,i)*q(b,j)*p**BigInt((a-i)*j)*B(i,j,c)*P0(a+b-i-j)}
 memo.set(k,x);return x}
return {B,P,P0}
}
let s=solver(3n);
if(s.P(1,1,2)!==48384n||s.P(1,2,1)!==48384n||s.P(2,2,2)!==75557854718710339239936n)throw Error("recurrence");
for(let a=0;a<=2;a++)for(let b=1;b<=3;b++)for(let c=1;c<=b;c++)if(s.P(a,b,c)!==s.P(a,c,b))throw Error("duality");
const p=3;
function census(a,b,c){let d=a+b+c,N=p**d,V=Array.from({length:N},(_,x)=>Array.from({length:d},(_,i)=>Math.floor(x/p**i)%p)),id=x=>x.reduce((s,v,i)=>s+v*p**i,0),add=(x,y)=>id(V[x].map((u,i)=>(u+V[y][i])%p)),neg=x=>id(V[x].map(u=>(p-u)%p)),orbit=x=>V[x].slice(a,a+b).some(Boolean)?id(V[x].map((u,i)=>i>=a+b?0:u)):x,mi=new Map(),bit=0;
for(let x=1;x<N;x++){let q=orbit(x),r=orbit(neg(x)),s=Math.min(q,r);if(!mi.has(s))mi.set(s,bit++)}
let f=Array.from({length:N},(_,x)=>{if(!x)return null;let q=orbit(x),r=orbit(neg(x)),s=Math.min(q,r);return [mi.get(s),q!==s?1:0]});
let subs=new Map([["1",[0]]]),Q=[[0]],seen=0;for(let head=0;head<Q.length;head++){let K=Q[head],set=new Set(K);for(let x=1;x<N;x++){if(set.has(x))continue;let y=add(x,x),arr=[...K,...K.map(k=>add(k,x)),...K.map(k=>add(k,y))].sort((u,v)=>u-v);let key=arr.join();if(!subs.has(key)){subs.set(key,arr);Q.push(arr)}}}
let stable=[];for(let K of Q){if(K.length===1||K.length===N)continue;let set=new Set(K),hasY=K.some(x=>V[x].slice(a,a+b).some(Boolean));if(hasY&&!Array.from({length:c},(_,i)=>p**(a+b+i)).every(x=>set.has(x)))continue;let constraints=new Map(),impos=false;for(let x=1;x<N;x++){if(set.has(x))continue;for(let k of K){let y=add(x,k),[i,s]=f[x],[j,t]=f[y];let mask=(1<<i)^(1<<j),val=s^t;if((!mask&&val)||(constraints.has(mask)&&constraints.get(mask)!==val)){impos=true;break}constraints.set(mask,val)}if(impos)break}if(!impos)stable.push([...constraints.entries()])}
let cnt=0;for(let mask=0;mask<(1<<bit);mask++){let decomp=stable.some(cs=>cs.every(([m,v])=>(((m&mask).toString(2).match(/1/g)||[]).length&1)===v));if(!decomp)cnt++}
return {a,b,c,N,bit,subgroups:Q.length,stable:stable.length,prime:cnt}
}
for(let [a,b,c,answer]of [[1,1,2,48384],[1,2,1,48384],[1,1,1,72],[0,1,2,0]]){
 let v=census(a,b,c);if(v.prime!==answer)throw Error("literal census");
}
```

## Archive links

- [Binary doubly dual hyperoval seam](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/binary_mixed_cover_doubly_dual_bent_and_orthogonal_shadow_obstruction.md) uses annihilators to retain a second compatible support decomposition. Here the annihilator reverses the entire module lattice; the incidence algebra inverts before forgetting marks.
- [November S195 endpoint-typed path-cover algebra](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/session195/pathcover-algebra/PROOF.md) retains the composition interface before taking a formal inverse. The subspace interval convolution is a finite literal analogue for lexicographic prime factors.
- [First-25 mixed 3q tournament clock automorphisms](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/first-25-mixed-tournament-clocks-3q-uniform-automorphisms.md) distinguishes two order-reversed lexicographic products by actual marked arrows. Our result says their factor counts and more general contragredient action counts may agree despite that distinction.

The duality is an invariant of specified affine actions and marked prime-factor layers; it does not count isomorphism classes by itself, or establish the Chan–Pak or Gilbreath conjectures.
