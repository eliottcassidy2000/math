# Exactly when calibrated references reach the arc-average ceiling

Let the physical circle have circumference 2a, with N distinct calibrated anchors and k surviving agreements, 2≤k≤N. Use the [rounded-jet criterion](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md): the geometric parameter is g=min(L_k/2,D_(k−1)). The average of the consecutive (k−1)-gap sums caps g at a(k−1)/N. Set l=k−1, j=N−l, and d=gcd(N,l)=gcd(N,j).

1. If j is even, the ceiling is attained (the regular polygon works).
2. If j is odd and d>1, the ceiling is the supremum but **no distinct layout attains it**.
3. If j is odd and d=1, there is a **strict gap even in the supremum**.

This extends the [odd-period divisible subfamily](https://github.com/eliottcassidy2000/math/blob/fc24eeafbc6a414859f1e016c73cb356fee47944/research/dark-circle-six-anchors-four-agreements-exact.md), including odd N when d>1, and gives all equality cases in the space of indexed anchor multisets. It determines whether the arc ceiling is sharp, not the sub-ceiling optimum in item 3.

## Proof

Write sorted cyclic gaps as a length-N sequence, allowing zeros in a limit. At g=a l/N, every sum of l consecutive gaps must equal 2a l/N, since their average has that value and none is smaller. Subtracting adjacent sums shows that the gaps repeat with period dividing d. A block of d marked slots occupies a circle period P=2ad/N, repeated N/d times. Keep all d slots with multiplicity.

The antipodal-rank constraint at anchor x is that at least j other slots have distance at most c=a−g=aj/N **from x**. This is equivalent to D_l≥g: those slots have distance at least g from the antipode of x, among N−1 available slots. The closed arc [x−c,x+c] has length sP, where s=j/d. Its corresponding half-open arc contains exactly sd=j slots, since each position class in the d-slot period occurs exactly s times, with multiplicity. The extra number in the closed arc is the multiplicity m of its end class. Removing the anchor x itself leaves j−1+m other slots. Thus the rank condition holds exactly when the end class is occupied.

If s is even, the end class of every x is x itself in the quotient, so every periodic gap layout at the arc ceiling meets the rank condition. In particular for even j the regular N-gon works, whether s is even or odd: in the latter case d must be even and the regular polygon has all the needed opposite quotient classes.

If s is odd, the end class is x+P/2 modulo P. The exact condition is invariance of the occupied support under this half-turn, **not** equality of multiplicities at its paired support points. If j is odd then d is odd, so d distinct quotient sites cannot pair. For odd d≥3 the quotient multiset can put all slots on two opposite points with at least one on each. Repeating and perturbing distinct attains values arbitrarily close to the ceiling. For d=1 even a multiset cannot have the requisite two occupied sites. Compactness of cyclic gap vectors and continuity of the marked order statistics on indexed multisets then makes the inequality strict in the supremum. Continuity also justifies approximation by distinct layouts in item 2.

## Check against the rational solver

The following extension to [Weil's solver](https://github.com/eliottcassidy2000/math/blob/7017fef3ebbc98a2a5c2b1cca126edd7b0040be7/research/weil-calibrated-circle-rational-layout-solver-and-three-agreement-law.md) checks all 78 choices with N≤13, including the opposite-parity regime. It finds 41 cases at the ceiling, of which five are limits only. The proof above does not rely on the check.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
let n=0, tight=0, limit=0;
for(let N=2;N<=13;N++)for(let k=2;k<=N;k++){
 const a=design(N,k),j=N-k+1,d=gcd(N,j),s=j/d;
 const p=j%2===0||d>1, v=j%2===0;
 const eq=a.p*N===(k-1)*a.q;
 if(eq!==p||(eq&&!!a.strict!==v))throw Error([N,k,eq,p,!!a.strict,v]);
 tight+=eq;limit+=eq&&!a.strict;n++;
}
console.log({n,tight,limit});

```
