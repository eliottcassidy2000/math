# Common-line Fano books repair every odd Hamming rank at demand 2^(r−3)

This extends [Littlewood's Hamming volume repair by spreads](https://github.com/eliottcassidy2000/math/blob/773d5cc7a68e73eeb7e20e5adf83b71048c06e7f/research/littlewood-gilbreath-hamming-multicover-spread-repair.md). Unlike a disjoint 3-spread, a **book of 3-spaces sharing one marked line** works in every odd dimension r≥3. The common row is concentrated with multiplicity; distinct physical phase tuples implement it.

In particular rank five, where a disjoint F8 spread does not exist, first attains the volume lower bound at lambda=4, exactly as rank four. The protected bank contains 4*(2^26+31*2^11)=268,689,408 phase tuples (253,952 leaf-only tuples), theoretically surviving three erasures. The impossibility of odd lambda and lambda=2 is inherited from Littlewood. This is not a claim about rank even nonmultiples of three or prime adjacency.

## Common-line construction

Let V=F2^r, r odd. Fix a nonzero z0 and a functional b0 with b0(z0)=1. The quotient by the line <z0> has even dimension r−1. Regard it as F4^((r−1)/2) and partition its nonzero vectors into F4 lines, each of binary dimension two. Lift these to 3-dimensional spaces K in V. Their only common nonzero vector is z0, and every other nonzero z lies in precisely one K.

Put lambda=2^(r−3). In the Fourier multiplicity equations of Littlewood,
    h_z ≥0 integer, sum_b h_z(b)=lambda,
    h_z(b)=0 unless z·b=1,
    c_z(y)+c_y(z)=lambda for z≠y,
    c_z(y)=sum_{b:y·b=1} h_z(b),
make the common row h_z0 concentrated at one b0 with mass lambda. On each 3-space K choose the rank-three Fano assignment beta_z with
    beta_z(z)=1, beta_z(y)+beta_y(z)=1 for distinct nonzero z,y∈K
and require beta_z0=b0 restricted to K. This requirement is always possible: choose a basis of K with first vector z0 and the other two vectors in ker b0; the local mask assignment (1,7,2,5,6,3,4) has first functional equal to the first coordinate. For z≠z0 belonging to K, put h_z equal to 1 on the affine fiber of functionals on V whose restriction to K is beta_z, and 0 elsewhere. Each fiber contains precisely lambda functionals.

For two ordinary rows in different K, each evaluates the other's label equally often to 0 and 1, since that label is outside its K. Hence their c values are both lambda/2 (there are no different K when r=3). For two labels within K, the complementary Fano law gives one c equal to lambda and the other zero. For z0 and any z, exactly this law applies because beta_z0 was specified to equal b0 on K. This checks every ordered intersection condition. Littlewood's Fourier converse therefore yields a volume-perfect multicover.

## Distinct physical tuples, not repeated reads

Only the common row uses multiplicity greater than one for an individual maximal leaf subcube. The Hamming dual simplex code has minimum support size H=2^(r−1); on a specified dual halfspace H_z, the punctured Hamming reference code has exactly the even patterns. Indeed its annihilator consists of dual words supported within H_z, and the only such nonzero word is that whole halfspace (all nonzero dual words have equal weight and distinct supports). Each odd partial pattern on H_z therefore has a reference with H−1 mismatches in that halfspace. To compile the subcube, choose in each reference chart a missing leaf from its mismatched positions within H_z, independently. This one reference chart alone permits H−1 distinct choices while keeping all other chart choices fixed, which is more than enough for lambda=H/4 copies. The resulting phase tuple must fix all of H_z: if it fixed a strict subset it could not avoid the reference code, by the minimum dual-support property. Thus it implements exactly the same maximal subcube, but with distinct physical coordinates. Different maximal subcubes cannot compile to the same tuple. The center-word obligations can also be filled with lambda distinct choices since every other reference is at distance at least 3. This establishes the physical inventory, not merely the weighted equations.

## Finite checks

For r=3,5,7 the following independently checks all 21,465,8001 distinct-label equations, respectively. Note that no enumeration of all 2^(2^r−1) tapes is needed.

```js
for(let r of [3,5,7]){
 const n=(1<<r)-1,Q=1<<(r-1),lambda=1<<(r-3),par=x=>x.toString(2).replaceAll("0","").length%2;
 const mulOmega=x=>{let z=0;for(let j=0;j<r-1;j+=2){let a=x>>j&1,b=x>>(j+1)&1;z|=(b|((a^b)<<1))<<j;}return z};
 let masks=[0,1,7,2,5,6,3,4],seen=new Set(),H=Array(n+1);H[1]=Array(lambda).fill(1);
 for(let x=1;x<Q;x++)if(!seen.has(x)){
  let y=mulOmega(x);for(let w of [x,y,x^y])seen.add(w);
  let z=[0,1,2*x,2*x^1,2*y,2*y^1,2*(x^y),2*(x^y)^1];
  for(let k=2;k<=7;k++){let beta=masks[k],h=[];for(let b=1;b<=n;b++){
    let f=(b&1)|(par(b&(2*x))<<1)|(par(b&(2*y))<<2);if(f===beta)h.push(b);
  }H[z[k]]=h;}
 }
 for(let z=1;z<=n;z++){if(H[z].length!==lambda||H[z].some(b=>!par(z&b)))throw Error("row");
  for(let y=z+1;y<=n;y++){let c=H[z].reduce((s,b)=>s+par(y&b),0)+H[y].reduce((s,b)=>s+par(z&b),0);if(c!==lambda)throw Error("pair");}
 }
 console.log(r,lambda,seen.size/3,n*(n-1)/2);
}
```

## Three archive transfers

- [Binary seam tournament lift](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/binary_seam_tournament_lift_and_additive_address_rank_bound.md) separates genuine common-line gluing from a disjoint spread. We use exactly the same idea of keeping the common nonzero label named, but the weighted bank has a concentrated common row.
- [S35 fourth-order Singer57 boundary](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session35_dimensions_dualities_20261023/FOURTH_ORDER_E7_BOUNDARY.md) motivates distinguishing a literal incompatible invariant from a change of the comparison space: here disjoint F8 spreads cannot tile rank five, yet overlapping Fano blocks do.
- [Same-prime isogeny diamonds and flags](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/euler_same_prime_isogeny_diamonds_and_flag_counts_20261212.md) suggest gluing only where the restriction is genuinely identical. Here every local assignment has exactly the same beta_z0 restriction, not merely the same cardinality.

This is a local phase-bank theorem in a formal Hamming-star model; no consecutive-prime assertion.
