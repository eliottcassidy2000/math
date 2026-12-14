# Planting a consecutive safe block at every dyadic scale preserves density

Fix C>0 with D=2C nonsquare. Given **any** independent integer port-root bank A, there is an independent bank A′ which contains at least c X^(1/3) consecutive roots in every large dyadic interval [X,2X), X=2^j, and
```
|(A′ △ A)∩[1,M]| = O_(C,ε)(M^(2/3+ε))   (every ε>0).
```
So lower density, upper density, and ordinary density when it exists are all unchanged, while upper Banach density is 1. At center 23, apply this to the [single bank with lower density 9573/10780](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md). There is no assertion that leaves in a lifted infinite star have finite-window height bounds.

## There are linearly many starts, not just one

In the [diagonal rotation proof](https://github.com/eliottcassidy2000/math/blob/2e646cc5d98234cecb84e2a249c2bc24a1c3a902/research/ramanujan_square_sum_consecutive_root_windows_and_infinite_limsup_20261214.md) take L=floor(X^(1/3)/4), and let U be the complement of the intervals of radius 1/(16L) about −s/√2 for 0≤s≤2L−2. Its measure is at least 3/4 and it has O(L) component intervals. A start a∈[X,3X/2) with fractional part of √2a in U gives a safe block [a,a+L−1]: the diagonal error is ≤(L²+2D)/X<1/(16L) once X is large, including the repeated-root test.

Take the largest continued-fraction denominator q of √2 with q≤floor(X/2). It has q≫X. The first q such fractional parts starting at X are paired within 1/q to a translated mesh of spacing 1/q. Counting the mesh in U after shaving 1/q off each end of each component leaves at least (3/4)q−O(L) points. Thus there are ≫X possible starts in [X,3X/2), with an absolute constant.

## Put the blocks together, then modify the given bank

Each positive root t has at most O(τ(|t²−D|)) neighbors in the entire graph: for any partner s, factor (z−s)(z+s)=t²−D; each signed divisor gives at most one s. The expression is never zero by nonsquareness. In particular the degree is O_(C,δ)((1+t)^δ) for every δ>0.

Induct over dyadic X. The total number of roots in the previously chosen blocks is O(X^(1/3)) by a geometric sum. Their full neighborhood has size O_(C,δ)(X^(1/3+δ)). A forbidden root rules out at most L starts. So only O_(C,δ)(X^(2/3+δ)) of the ≫X good starts can conflict with a previous block; take δ<1/3. This constructs an independent union W with one block at each sufficiently large dyadic scale, entirely independently of A.

Set A′=W∪(A∖N(W)). To count modifications through M, a planted root t adjacent to s≤M satisfies |t−z|(t+z)=|D−s²|. Since t−z is a nonzero integer, t≤D+M². Thus windows beyond D+M² cause no deletions through M. Summing the total degrees of all relevant windows gives O_(C,δ)(M^(2/3+2δ)); there are just O(M^(1/3)) inserted roots through M. This proves the claimed symmetric difference bound. The window insertion applies also to any bank attaining the optimal limsup.

## Three structural draws

- [Square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md): keep physical roots and residue coordinates separate; here a rotation gives possible starts, while degree controls literal contacts.
- [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md): local freedom and cross-fiber compatibility should be tested separately.
- [Gilbreath switch packing](https://github.com/eliottcassidy2000/math/blob/4e46f13bd419d885fe0b33abef3b2a40340c6453/05-knowledge/results/kaczynski_gilbreath_uniform_growing_delay_switch_packing_20261212.md): retain a large menu at every scale and charge old obstacles against the start parameter, not against all candidate contents.

## Finite replay

This replay found and cross-checked larger-than-proof blocks in the nine dyadic intervals with left endpoints from 256 through 65536 at center 23. The larger finite lengths are not asserted for the infinite construction.

```js
const D=46;
const con=(x,y)=>{const d=x*x+y*y-D,z=Math.floor(Math.sqrt(d));return z*z===d};
let old=[], reports=[];
for(let X=256;X<=65536;X*=2){
 const L=Math.floor(Math.cbrt(X)), bad=new Set();
 for(const t of old){
  // t is above sqrt(D), so z-s is a positive divisor.
  const F=t*t-D;
  for(let d=1;d*d<=F;d++)if(F%d===0){
    const s=(F/d-d)/2;if(Number.isInteger(s)&&s>=X&&s<2*X)bad.add(s);
  }
 }
 let result=null;
 for(let a=X;a+L<=2*X;a++){
  let ok=true;
  for(let i=0;ok&&i<L;i++){
   if(bad.has(a+i)){ok=false;break;}
   for(let j=0;j<=i;j++)if(con(a+i,a+j)){ok=false;break;}
  }
  if(ok){result=a;break;}
 }
 if(result===null)throw Error(X);
 old.push(...Array.from({length:L},(_,i)=>result+i));
 reports.push([X,result,L]);
}
for(let i=0;i<old.length;i++)for(let j=0;j<=i;j++)if(con(old[i],old[j]))throw Error([old[i],old[j]]);
if(reports.length!==9)throw Error(reports);
```

## Consequence of the density-one theorem

The [sharp nonsquare-center theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) gives natural density 1 for a single independent bank. Applying the insertion above shows that natural density 1 and an Ω(X^(1/3)) run at **every** sufficiently large dyadic scale can be achieved together, for every fixed positive center with 2C nonsquare. This strengthens the density corollary but does not change the edit estimate or imply a rate for the original density-one theorem.
