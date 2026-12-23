# Note 205: exact first projective full-ray redundancy boost and split-conic robust distance

2026-12-23. [Source 000205](https://github.com/anthropics/crypto-notes/tree/main/notes/000205-three-query-lcc-bound): README, entropy-trade argument, linear corrector normal form, stationary pairing and entropy proof sections, explicit projective quadratic constructions read; general real/nonlinear and many-query proofs sampled, no Lean build rerun. This transfers the project's line-recovery examples into exact fixed-bank target-distance geometry.

For homogeneous degree-d evaluations in PG(R,q), with 1<=d<q, define target distance Delta(A) for a bank A excluding a named target P to be the minimum number of nonzero sampled evaluations of a homogeneous degree-d polynomial whose value at P is nonzero. The criterion for recovering P in the presence of E wrong reads and F announced erasures is Delta(A)>=2E+F+1, since two distinct target values must have disjoint possible corrupted transcripts.

## Sharp first directional boost

Take R>=2 and let the bank be the union of h complete target rays: all q points other than P on each of h distinct lines through P. For h<=q+1,

    Delta(A)=h(q-d) + (d-1)*1[h=q+1 and all h target lines are coplanar].

This is an exact formula for every such bank, including arbitrary projective dimension. At h=q+1 there are exactly [R choose 2]_q configurations with the codimension-one directional obstruction, one for each projective line in the direction space PG(R-1,q).

Proof. Every target line has a nonzero degree-d restriction, hence at most d zeros in its q sample points. This gives h(q-d). If the h directions are disjoint from some hyperplane H in PG(R-1,q), take the corresponding ambient codimension-two subspace K not containing P with direction projection H. For clarity, identify the ambient vector space as <P>⊕V; take the subspace K inside V representing H. In the pencil of q+1 ambient hyperplanes containing K, exactly one contains P. Take any d others. Their product is nonzero at P and intersects each selected target line at d distinct points, since the ray direction is outside H. The lower bound is attained.

The required avoiding hyperplane exists whenever h<=q. For h=q+1 it exists unless the selected directions are exactly a projective line. To prove this equivalence, in the dual vector space each direction excludes one hyperplane of possible linear functionals. At most q such hyperplanes cannot cover: outside one hyperplane there are (q-1)q^(R-1) vectors and any other hyperplane covers at most (q-1)q^(R-2) of them. A cover by q+1 must achieve equality in this count, so the q other hyperplanes have pairwise disjoint portions outside the first. Hence all pair intersections are contained in the first hyperplane; by their common dimension R-2 they are one shared codimension-two subspace. Their normal directions therefore form a whole projective line. Conversely that pencil covers. This proves the claim, including when R=2.

If the directions make a projective line, the bank is exactly a projective plane minus P. Restriction of ambient homogeneous forms to that plane gives *all* plane degree-d forms, and a nonzero plane form has at most dq+1 projective zeros. Here is an elementary proof of this standard bound. If it has a line factor, its residual degree-d-1 polynomial has at most (d-1)q zeros on the complementary affine plane by the elementary degree root bound; add the q+1 points of the line. If no line factor, take a zero X: on each of q+1 lines through X at most d points are zero, so total <=1+(d-1)(q+1)<=dq+1. The bound is attained by the product of d concurrent lines missing P. It gives Delta=q(q-d+1)-1=(q+1)(q-d)+d-1.

Thus the first boost comes from a literal pencil completion in direction space, not from number of rows or rank alone. On PG(3,3) for degree two, there are 715 four-ray banks, exactly 13 have distance 5 and the other 702 distance 4 (the thirteen boosted configurations are precisely planes through P). On PG(2,5), all six rays have distance 19, rather than the independent-line sum 18. For d=3,q=5 the first boost is 12 to 14.

## Puncture persistence on the boosted bank

From a full plane minus P remove any e distinct samples with e<=q-d. The target distance is *exactly* q(q-d+1)-1-e, independently of their placement. The lower bound follows by losing at most e support sites. For equality choose a pencil center X outside the removed samples and P (such a point exists). At most e+1 pencil lines meet one of those protected points. At least q-e>=d pencil lines miss them all. The product of d such lines has maximal dq+1 zeros, while every removed sample and P are nonzero. Therefore there is no compensating gain from puncturing this boost. In PG(2,3), d=2, removing a single site leaves exactly 11 reads with target distance 4, in agreement with the earlier census. In PG(2,5), d=2, distances for 27,28,29,30 reads obtained this way are 16,17,18,19 respectively.

## Split conic and smooth conic target distance, exact for arbitrary named samples

For two distinct intersecting projective lines L,M, let O=L∩M, with P∈L but P≠O. Take a distinct selected sites on L\{O,P} and b on M\{O}. Then

    Delta(A)=min((a-d+1)_+, (a-d)_+ + (b-d)_+),

where z_+=max(0,z). A degree-d homogeneous polynomial restricted to the union gives two binary homogeneous forms of degree d agreeing at O, and conversely any such two forms extend (choose coordinates where the lines are x=0 and y=0, add the two polynomials, subtract the common O term). If the value at O is zero, the nonzero restriction on L has one forced root, giving the first bound and M can be identically zero. If the value at O is nonzero, each restriction has at most d sampled zeros, giving the second bound. In each case choose products of the appropriate linear root factors and fill unused degree by a factor nonzero at the relevant points P,O; scale one side to match at O. This attains the bounds for every placement.

Equivalently if b<=d, distance is (a-d)_+; if b>=d+1, it is (a-d+1)_+. Thus an entire second line buys at most ONE additional target-distance unit, even though it unlocks a genuinely nonline recovery. If a=d then Delta=1 as soon as b>=d+1, but such a bank cannot survive even one erasure.

If P=O instead, both restrictions are nonzero at O, and the exact distance is (a-d)_++(b-d)_+, with a,b now sample counts on the punctured lines. This distinguishes the apparent split-conic vs common-center budgets.

For a smooth conic containing P, restriction of degree-d plane forms yields all binary homogeneous degree-2d forms under the Veronese parametrization (every exponent from 0 to 2d occurs as a product of d quadratic monomials). Thus for s sampled sites on the smooth conic the exact target distance is (s-2d)_+. A split-conic bank with P away from O can attain target distance D via a=d+D-1,b=d+1, using 2d+D samples, precisely the same total as a smooth conic but with different field-size availability. These exact statements concern banks confined to the stated conics, not optimal arbitrary projective banks.

## Replay

Enumerated normalized quadratic forms f(P)=1 and every set of h<=q+1 full rays in three models. In PG(2,3): 243 forms, 15 banks; in PG(3,3): 19,683 forms, 1,092 banks; in PG(2,5): 3,125 forms, 63 banks. Every exact minimum matched the formula. In PG(3,3), counts for h=1,2,3 are 13,78,286 with distances 1,2,3; at h=4 the split 13 boosted and 702 ordinary was verified. 
```js
for(let [q,R] of [[3,2],[3,3],[5,2]]){let m=R+1,pts=Array.from({length:q**R-1},(_,i)=>i+1).map(x=>Array.from({length:R},(_,j)=>Math.floor(x/q**j)%q)).filter(a=>a.find(x=>x>0)===1),L=pts.length,mons=[];for(let i=0;i<m;i++)for(let j=i;j<m;j++)mons.push([i,j]);let evals=pts.map(p=>Array.from({length:q},(_,t)=>mons.map(([i,j])=>[t,...p][i]*[t,...p][j]%q)));let banks=[];function rec(a,start){if(a.length>0)banks.push({a,min:Infinity});if(a.length===q+1)return;for(let i=start;i<L;i++)rec([...a,i],i+1)}rec([],0);let N=q**(mons.length-1);for(let mask=0;mask<N;mask++){let c=[1,...Array.from({length:mons.length-1},(_,k)=>Math.floor(mask/q**k)%q)];let wt=evals.map(line=>line.reduce((n,x)=>n+ +(x.reduce((s,v,i)=>s+v*c[i],0)%q!==0),0));for(let b of banks){let w=b.a.reduce((n,i)=>n+wt[i],0);if(w<b.min)b.min=w}}let sums={};let rank=a=>{a=a.map(x=>[...x]);let r=0;for(let j=0;j<R;j++){let i=a.findIndex((x,k)=>k>=r&&x[j]);if(i<0)continue;[a[r],a[i]]=[a[i],a[r]];let z=1;while(a[r][j]*z%q!==1)z++;a[r]=a[r].map(x=>x*z%q);for(let k=r+1;k<a.length;k++){let f=a[k][j];a[k]=a[k].map((x,t)=>(x+q*q-f*a[r][t])%q)}r++}return r};for(let b of banks){let h=b.a.length,boost=h===q+1&&rank(b.a.map(i=>pts[i]))===2;if(b.min!==h*(q-2)+(boost?1:0))throw Error(JSON.stringify({q,R,b,boost}));let key=h+":"+b.min;sums[key]=(sums[key]||0)+1}console.log({q,R,N,L,banks:banks.length,sums})}
```

## Crosswalk

* [June S66 cyclotomic star directions](https://github.com/eliottcassidy2000/math/commit/8c85fbb5ab16a90872e2fb9cb498fa6a8af92ec4): direction count versus actual cyclotomic positions; here the first boost depends on a pencil of directions and a hyperplane that they block.
* [Projective hub ray-contraction lower direction](https://github.com/eliottcassidy2000/math/commit/d4704647c413cf4d3f8ad579212853f84c305a9e): ray compression preserves per-line data but hides the coplanarity test.
* [October Fermat A-cycle concurrent antipodes](https://github.com/eliottcassidy2000/math/commit/b4234f728c0516b5fc521c001d69e26f3d2508d5): marking an actual common center distinguishes a split conic hub from a target on a side.
* [Littlewood's first two noisy target bands](https://github.com/eliottcassidy2000/math/commit/6755297b5cd413c88267262421092b0cd71355e1), [Hadamard's global plane blocking](https://github.com/eliottcassidy2000/math/commit/7c1d577ad0d40e7aa1fdc1e3be5513677d6b1a63) and the recent conic classification motivate this first *full-ray* boost. It proves exactly when a collection of at most q+1 fully read rays beats the independent ray cost in arbitrary dimension. No universal third-band optimality or general LCC upper/lower bound is claimed.
