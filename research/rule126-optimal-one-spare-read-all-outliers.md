# A spare Rule 126 depth changes the optimal bank

[Euler's induction at the minimum 2e+3 budget](https://github.com/eliottcassidy2000/math/blob/306bf838c08b8320fdf421e3757773c35748ff12/research/euler-rule126-optimal-depth-banks-all-outliers.md) extends to the next budget, but the optimal seeds and the overlap objective both change. With e≥1 fixed, **at 2e+4 total reads there are exactly six eventual optimal banks** for the local weighted error envelope. The six seeds, for e=1, have offsets `{0,1,2,3,j,i}` where

    (i,j) = (8,5), (8,6), (8,7), (9,8), (10,8), (11,8).

For general e, shift one seed by s=2e−2 and adjoin all earlier offsets 0 through s−1. Each has limiting normalized cost r^s G(8,3,2), with G(8,3,2)=2.99107025… at r=ρ/θ. The sole active interpolation triple is {s+2,s+3,s+8}, though it may serve multiple common four-read sets. The extra read improves the leading cost by about 13.65% compared with the best minimum-budget bank. This is for the error envelope and does not assume the actual Rule 126 errors achieve it.

## Why more common reads change the optimization

Two explanations now share at least four good reads, and any chosen four can be made the common part by assigning the remaining 2e reads in disjoint groups of e. For m total readings, the same argument gives shared sets of size m−2e (provided that number is at least three). At the base law y(k)=w+d/(k+b), a perturbation corresponds to a quadratic P with leading coefficient δw and P(k)=(k+b)² δy(k). Thus on the shared set the exact local minimax radius is the largest leading coefficient of a quadratic under the corresponding independent symmetric bounds. Its dual minimizes weighted ℓ1 norm among representations of the leading coefficient by point evaluations. An optimal basic feasible solution has at most three nonzero weights (split weights into plus/minus variables and use the three coefficient constraints); fewer than three cannot extract the leading coefficient, since a monic quadratic can vanish at any two points. Each triple's weights are uniquely Lagrange's. The local norm is therefore precisely the **minimum** over triples in the shared set, not an upper estimate obtained by guessing a triple. Maximizing over shared sets gives the bank cost. For the nonlinear three-parameter model near an interior law, the linear extremal perturbations can be scaled by 1−o(1) to absorb quadratic errors, and the exact two-law numerator identity gives the matching diameter bound for fixed offsets.

For four shared reads the limiting bank objective is therefore max over 4-sets S of min over triples T⊂S of G(T), where G(i,j,k) is the sum of r^offset divided by the products of its two pairwise spacings in T. This also explains why adding a read can help despite the older banks already being exactly decodable.

## Six-read certificate

If the oldest offset s≥14, take a worst triple among the remaining five and add the oldest read to it. The triple from the five costs at least 3.4638 by the [five-read theorem](https://github.com/eliottcassidy2000/math/blob/72fbc363af5bffaa40b1e0b35e212af04ed04822/research/rule126-one-outlier-optimal-five-depth-bank.md); the three alternatives containing the oldest read cost at least r^s/s²>4.85. This excludes all large offsets in the limiting search. It also gives compactness for eventual finite-depth optimization: if s→∞ with s≤N/2 then the oldest read's term tends to infinity, and for s>N/2 it is at least r^(N/2)/N⁴ when the shifted read depth is at least 1. The other five already have the uniform eventual five-read bound.

For offsets up to 13, exact rational comparison gives the six winners. Every losing bank has a four-set all of whose triples are strictly more costly than (8,3,2). Each winning bank has a shared four-set where (8,3,2) is the strict minimum, and each four-set has either that triple available or a strictly cheaper one. The comparisons below use 1.63203<r<1.63205; the endpoints follow from the same ρ and θ brackets as in the three-depth calculation. The named active triple keeps the finite-depth tie exact.

~~~js

const B=100000n,L=163203n,U=163205n;
function z(i,j,k,r) {
 i=BigInt(i);j=BigInt(j);k=BigInt(k);const a=i-j,b=j-k,c=i-k;
 return [b*r**i+a*r**k*B**(i-k)+c*r**j*B**(i-j),a*b*c*B**i];
}
const gt=([a,b],[c,d])=>a*d>b*c;
const low=z(8,3,2,L),up=z(8,3,2,U),sig="8,3,2";
const wins=new Set(["8,5","8,6","8,7","9,8","10,8","11,8"]);
for(let i=5;i<=13;i++)for(let j=4;j<i;j++)for(let k=3;k<j;k++)
for(let l=2;l<k;l++)for(let m=1;m<l;m++){
 const x=[i,j,k,l,m,0],win=k===3&&l===2&&m===1&&wins.has([i,j].join());
 let lose=false,active=false;
 for(let p=0;p<3;p++)for(let q=p+1;q<4;q++)
 for(let s=q+1;s<5;s++)for(let t=s+1;t<6;t++){
   const [a,b,c,d]=[x[p],x[q],x[s],x[t]];
   const T=[[a,b,c],[a,b,d],[a,c,d],[b,c,d]];
   const greater=y=>gt(z(...y,L),up);
   if(T.every(greater))lose=true;
   if(win && !T.some(y=>y.join()===sig || gt(low,z(...y,U))))throw Error("no upper witness");
   if(T.some(y=>y.join()===sig)&&T.every(y=>y.join()===sig||greater(y)))active=true;
 }
 if(win?!active||lose:!lose)throw Error("bank "+x);
}

~~~

## Prepend induction

For any bank with more than six reads, remove offset zero and translate the remaining bank down by its smallest offset a≥1. Its cost before translation is at least r^a times the optimum with one fewer read. Consequently equality at the induction bound r times the previous optimum forces a=1 and an optimal tail.

Conversely prepend zero to a translated optimal tail. Consider a new shared set {i,j,k,0}, i>j>k. If k≥2 compare with {i,j,k,1}; each corresponding triple unchanged or strictly increases when replacing 0 by 1, since G(i,j,k) increases with k for fixed i,j. If k=1 and j≥3 compare with {i,j,2,1} using 0↦1, 1↦2; the only other comparison needed is G(i,1,0)<G(i,2,1) for i≥3, which follows term by term. If k=1,j=2 then the new set contains (2,1,0), whose cost 3.4638 is strictly below even the first translated optimum r·2.9910…. Thus every new set has a cheaper triple or inherits the very same active triple from an old set. Old active sets remain, so exact ties survive for large N, by bounded offsets and the strict gaps. Iterating proves the classification.

Archive connections: [marked 24-cell invariant line](https://github.com/eliottcassidy2000/math/blob/ac7581aa2e02219d8c75495fb3e3f6f91f8c0551/research/twenty-four-cell-no-regular-s4-action-hurwitz-comparison.md) separates an inherited obstruction from new symmetry; [mixed Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) keeps the marked read through a mask change; [retiming contiguous guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) keeps the accepted windows fixed while changing placement. Here the shared four-set is the surviving window and one triple does all the limiting work. No claim about actual prime gaps or Rule 30 follows.
