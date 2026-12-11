# Marked observers can correct any fraction below 1/(2√3)

[Hadamard's signed-graph template](hadamard_tournament_first_moment_observers_fault_fraction_20261211.md) broke the quarter barrier and reached 5/18. Using the same templates but replacing the 3-coordinate bound by an exact small antichain calculation raises the universal error fraction to every fixed **θ<1/(2√3)≈0.288675**. The bank still has O_θ(n/log n) distinct first-moment observers for every large even parent; the auxiliary-vertex odd-parent version is unchanged.

Let r>1/2 be defined by x=r(1−r)=(3−√3)/6, so r≈0.696660. Bias each sign toward the template with probability r. Hadamard's graph guarantees any two-site equal-magnitude difference sees a template satisfying its preferred comparison with probability ≥1−1/n. Its zero rate is at most 2x+(1−4x)/n. One-site differences and two unequal magnitudes have zero collision rate.

On exactly three sites, a zero weighted sum with three nonzero coefficients can have only one antipodal pair of sign configurations: after absorbing coefficient signs, it requires one positive weight to equal the other two combined (and this can hold for at most one weight). The probability of the two assignments is at most r³+(1−r)³=1−3x<2x. This uses **zero** as the target; applying an arbitrary-target three-site bound loses the improvement.

For support at least four, freeze all but four of its nonzero coordinates, then absorb coefficient signs. Any equal weighted sum is an antichain in the four-cube. Each coordinate has bias r or 1−r. Up to a coordinate permutation and complementing the whole antichain, use b=0,1,2 coordinates with the opposite bias. The largest probability over all cases is the complete two-element layer for b=2, at

    r⁴ + (1−r)⁴ + 4r²(1−r)² = 1−4x+6x² = 2x.

For transparency the other cases have strict rational bounds: enumerate the 168 antichains, exclude the full two-element layer only in b=2, and upper-bound each atom by substituting r≤69667/10⁵ and 1−r≤30335/10⁵. The three maximal integer numerators over denominator 10²⁰ are

    b=0 : 41028469692359270420
    b=1 : 36955098759557764396
    b=2 : 41421340409541682421

all strictly below 2x. An exact replay for this finite step:

~~~js
const pc=i=>i.toString(2).replaceAll("0","").length;
const I=Array.from({length:16},(_,i)=>i);
for(let b=0;b<=2;b++){
 let max=0n,count=0;
 for(let m=0;m<65536;m++){
   const A=I.filter(i=>m>>i&1);
   if(A.some((i,k)=>A.slice(k+1).some(j=>(i&j)===i||(i&j)===j)))continue;
   count++;
   if(b===2 && String(A)==="3,5,6,9,10,12")continue;
   const z=A.reduce((s,i)=>{
     const d=BigInt(pc(i^((1<<b)-1)));
     return s+69667n**(4n-d)*30335n**d;
   },0n);
   if(z>max)max=z;
 }
 console.log(b,count,String(max));
}
~~~

The dense zero rate remains O(s^(-1/2)) on support s: copy the template with probability 2r−1 and otherwise take a fair sign, then use the fair antichain bound on the fresh coordinates. The same sparse/dense union and Chernoff arguments as Hadamard now give a bank with pairwise scalar-report distance >2θm for every θ<(1−2x)/2=1/(2√3). Duplicate observers occur with vanishing probability because each column has mass at most r^n. This proves the correction guarantee for arbitrary integer reply errors; it does not claim the threshold is optimal over other observer laws.
