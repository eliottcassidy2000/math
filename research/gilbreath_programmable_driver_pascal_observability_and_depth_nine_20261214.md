# A programmable Gilbreath boundary, exact Pascal readout, and depth nine on actual primes

Sources: the [overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cc87f348104a39851a7cd33bd36dd42b46cb299c/cards/marked-ray-escape/gilbreath-overlap-residue-chamber-alias.md), [depth-eight prime carry](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md), [common-driver budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md), and the [tournament/square-sum extension ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/extension-ledger-and-arithmetic-guard-separators.md). The last suggests proving which literal state can be separated by a future input, not just choosing a convenient state.

## Right-edge state and programmable left drivers

An integer tape of length n has right-edge values c=(c_0,…,c_(n−1)), one at each depth. An appended entry z produces precisely the new edge
```
a_0=z, a_(j+1)=|a_j−c_j|.
```
Every c in the nonnegative integer orthant occurs. Reconstruct a shorter tape with edge (c_0+c_1,…,c_(n−2)+c_(n−1)) inductively, then append c_0; the rule gives c exactly. If two right-edge states first differ at j, append z=sum_(i<j)c_i+min(c_j,c'_j). All earlier comparisons see the same driver and the same appended-column entry; at j, one comparison is zero and the other nonzero. If the two c_j differ by at least two, increase z by 1 and obtain strict opposite signs. Thus the vector c is the exact minimal state for all future signed-column measurements on integer tapes (distinct vectors are separated in a single appended column). This is the same type of completion test as separating two literal square-sum endpoints, not an equality between the problems.

For each b≥0, choose z=b+sum c_j. Then all folds use the nonnegative branch and the new apex is exactly b. Therefore a common right tape may be extended to give *any prescribed future driver sequence* for two shared-boundary left tracks. Combined with the common-driver budget, this gives a sharp if-and-only-if: every nonincreasing trajectory of nonnegative integer distances of fixed parity is realizable, starting at the given pair. For a prescribed decrease from D to D', choose the next driver as the smaller track plus (D−D')/2; for no decrease, choose a driver above both tracks. Build the right tape recursively by the displayed formula. In particular the cumulative modular debt is an exact description of all possible integer schedules when the common future tape is unconstrained. It is not a description of all prime-tape schedules.

## Exact apex-only readout on the large branch

When every probe z is at least the sum of each edge under comparison, the transition is c'_k=z−sum_(j<k)c_j. Two edge vectors subjected to the same probes have differences governed by minus strict prefix summation. After t probes the apex difference is
```
(-1)^t sum_(l=0)^(n−1) binom(l+t−1,t−1) (c_(n−1−l)−d_(n−1−l)).
```
Indeed the t-fold strict sum counts increasing chains of length t−1 between initial coordinate j and final coordinate n+t−1. After subtracting the known probe contributions and row signs, the first n observations have symmetric matrix B[r,l]=binom(r+l,r), 0≤r,l<n. Vandermonde gives B=PP^T with P[r,j]=binom(r,j), lower unitriangular. Thus n exact apex readings recover all n boundary marks integrally, with determinant one; the same operation reduced modulo any M recovers exactly their residues. This is Pascal transport on a part of the dynamics where the absolute-value signs are fixed. Reduction mod 2 is the Rule-90/Pascal arithmetic, not a Frobenius lift across arbitrary comparison boundaries.

Sharpness even with complete observation of the first n−1 apices on this large branch: take reversed edge differences (-1)^l binom(n−1,l) and add a common baseline to make both tapes nonnegative. The first n−1 rows annihilate this vector by finite differences (their degrees are below n−1); row n gives (-1)^(n−1), because its leading coefficient is 1/(n−1)!. Thus the n-th apex difference is a unit up to sign. These two tapes defeat *every* common choice of probes that stays on the large branch, not just a particular sampling schedule.

## Two unconditional depth-nine aliases on consecutive primes

A sieve to 200,000,000 looked for a strict all-fall prefix, exact shared tail, a left-seed separation M, and common right-prime anchor modulo 2M. This produces:

| M | Start of prime blocks | Left seeds | Breakpoints B_8, B_9 | Apices |
|---:|---|---|---|---|
| 12 | 16,137,353 and 146,219,729 | 13,25 | 11,15 | 2,10 |
| 6 | 4,685,843 and 14,608,271 | 13,19 | 11,18 | 5,1 |

The modulo-6 pair was independently posted in the [one-period study](https://github.com/eliottcassidy2000/math/blob/cd1ee960f51fae0679b1cd4a1976a6a9196398ce/research/gilbreath_delayed_carry_depth_nine_exact_one_period_20261214.md); the modulo-12 pair is different. In each pair **the first eight comparison rows agree in every position**, all input prime labels agree modulo 2M, and all half-gap rows through depth eight agree modulo M; the ninth comparison is strict and opposite. The lower modulus 12 now reaches depth nine; there is no claim that the earlier modulus-30 witness has been extended. Verified by independent trial division over the full prime intervals and by exact triangle replay below. This demonstrates blind spots in finite modular histories; neither pair involves the prime-2 boundary of Gilbreath's conjecture.

~~~js
const W=[{"P":[16137353,16137379,16137383,16137389,16137397,16137413,16137431,16137461,16137463,16137469,16137481],"Q":[146219729,146219779,146219783,146219789,146219797,146219813,146219831,146219861,146219863,146219869,146219881],"prev":11,"B":15,"apices":[2,10]},{"P":[4685843,4685869,4685873,4685887,4685893,4685903,4685911,4685917,4685921,4685927,4685953],"Q":[14608271,14608309,14608313,14608327,14608333,14608343,14608351,14608357,14608361,14608367,14608393],"prev":11,"B":18,"apices":[5,1]}];
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
function chart(p){
 let row=p.slice(1).map((x,i)=>(x-p[i])/2),r=[row],s=[];
 while(row.length>1){let z=row.slice(1).map((v,i)=>v-row[i]);s.push(z.map(Math.sign));row=z.map(Math.abs);r.push(row);}
 return [r,s];
}
W.forEach(({P,Q,prev,B,apices},i)=>{
 const M=[12,6][i];
 for(const p of [P,Q]){const a=[];for(let x=p[0];x<=p.at(-1);x++)if(prime(x))a.push(x);if(String(a)!==String(p))throw Error("prime consecutivity");}
 if(P.some((p,j)=>(p-Q[j])%(2*M)))throw Error("prime residues");
 const [[r,s],[u,v]]=[P,Q].map(chart);
 if(String(r[0].slice(1))!==String(u[0].slice(1))||u[0][0]-r[0][0]!==M)throw Error("boundary");
 for(let j=0;j<9;j++)if(r[j].some((p,k)=>(p-u[j][k])%M))throw Error("row residues");
 for(let j=0;j<8;j++)if(String(s[j])!==String(v[j]))throw Error("comparison prefix");
 if(s[8][0]!==1||v[8][0]!==-1||r[8][0]!==r[0][0]-prev||B!==r[0][0]+r[9][0]||String([r[9][0],u[9][0]])!==String(apices))throw Error("last split");
});
~~~
