# 191 — Exact first cancelling-digit height and alternating carry-run census

Cycle 9/223 (2026-12-23). [Pinned source 191](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable). Earlier independent pass read the mathematical proof sections and explored p-adic projective sheets. This dedicated pass reread carries.tex: the source uses signed convergent recurrences xi_(i+1)=xi_(i-1) +/-400 x_i xi_i. Its digits are coupled to guessed block lengths and alternating separators rule out spurious computation carries. Here remove those extra constraints and ask for the exact first unrestricted bounded-height integer cancellation. The distinction matters: alternation actually permits a slightly LOWER arbitrary digit cancellation, not a counterexample to the source's constrained carry proof.

## 1. Integer kernel of a signed continuation

Let xi_0,xi_1 be a Z-basis of Z², xi_(i+1)=xi_(i-1)+a_i xi_i, i=1..m, all integer a_i with A=min |a_i|>=3. Seek a nonzero digit vector d=(d_0,...,d_(m+1)) with sum d_i xi_i=0, minimizing ||d||_infty.

The integer kernel has basis r_i=e_(i+1)-e_(i-1)-a_i e_i. Indeed subtract multiples of r_i to eliminate the highest remaining digit down to xi_0,xi_1, which are independent. The r_i are independent by the same triangular elimination. Thus every cancellation has UNIQUE integer carry coefficients c_i, i=1..m, with c_0=c_(m+1)=0, and

    d_0=-c_1, d_(m+1)=c_m,
    d_i=c_(i-1)-a_i c_i-c_(i+1).

## 2. Sharp first height: A-1 or A

Choose the first index i where |c_i| reaches its positive maximum M. Its previous absolute value is <=M-1, its next <=M. Therefore

    ||d||_infty >= (A-2)M+1 >= A-1.

A single local relation at a minimum-|a| index gives height A. So only A-1 or A can be the first cancellation height. If height A-1 is attained, M=1 (since A>=3). Hence each c_i is 0 or +/-1. Split the support into maximal consecutive runs.

For a run [s,t]:
- A singleton fails because its digit magnitude is |a_s|>=A.
- At each endpoint only one neighboring carry is active. To reach height <=A-1 the coefficient must have magnitude A and the active term must cancel one unit of a_i c_i.
- In the interior two neighbor terms contribute a value in {-2,0,2}; only the two-unit cancellation can reach height <=A-1. Hence all interior |a_i|<=A+1, and both signs must satisfy c_(i-1)=sgn(a_i)c_i, c_(i+1)=-sgn(a_i)c_i.
- Combining successive conditions forces the signs of a_i to alternate along the entire run.

Conversely, any interval of length >=2 with endpoints |a|=A, interiors |a| in {A,A+1}, and alternating signs, admits precisely two carry orientations: choose c_s=+/-1 and propagate c_(i+1)=-sgn(a_i)c_i. For any collection of such runs separated by at least one zero carry, all nonrun digits have magnitude <=2<=A-1; the run conditions ensure the others obey the bound. Thus:

    first height A-1 iff such an admissible alternating interval exists;
    first height A otherwise.

This classifies ALL height-(A-1) cancellation vectors, not merely a sufficient test. Constant sign gives A exactly; a pair of opposite minimum coefficients gives A-1. No assumption on growth of the convergent vectors needed.

## 3. Exact finite run census and fourfold oscillation

Let F_i count carry vectors on positions 1..i built from admissible runs, including empty. Set F_0=F_-1=1. The rightmost site is either zero or ends an admissible run [s,i]. The latter contributes two orientations and F_(s-2) choices on the leftover prefix. Therefore

    F_i=F_(i-1)+2 Σ_[s,i] admissible F_(s-2).

The number of nonzero cancelling digit vectors of height <=A-1 is F_m-1 by kernel uniqueness. If every coefficient has absolute value A and signs alternate, all intervals of length >=2 qualify. Then F_0=F_1=1,F_2=3 and

    F_m=2F_(m-1)-F_(m-2)+2F_(m-3), m>=3.

The characteristic polynomial is (X-2)(X²+1). The exact solution is

    F_m=[4·2^m + cos(pi m/2) - 3 sin(pi m/2)]/5.

Sequence including empty: 1,1,3,7,13,25,51,103,... . The bounded correction to 4·2^m/5 has period FOUR. This is a literal carry-run phase cutoff, not a claim of topological Bott periodicity. For all-400 alternating signed coefficients the first cancelling digit height is 399 for m>=2; same-sign coefficients have height 400.

## 4. Exhaustive replay

Checked every sequence of length1..5 with coefficients in {+/-3,+/-4,+/-5}: 9330 sequences. For each, enumerate all ternary carry vectors, verify the first height and number at A-1 against the recurrence. The maximum-carry inequality rules out any larger carries at that threshold.

```js
let checked=0;
function run(a){
 let m=a.length,A=Math.min(...a.map(Math.abs));
 let admiss=(i,j)=>j>i&&Math.abs(a[i])===A&&Math.abs(a[j])===A&&a.slice(i,j+1).every((x,k)=>Math.abs(x)<=A+1&&(k===0||x*a[i+k-1]<0));
 let F=[1,1];for(let j=0;j<m;j++){let v=F[j+1];for(let i=0;i<j;i++)if(admiss(i,j))v+=2*F[i];F.push(v)}
 let count=0,min=1e9;
 for(let z=0;z<3**m;z++){
  let t=z,c=Array(m+2).fill(0);for(let i=1;i<=m;i++){c[i]=t%3-1;t=Math.floor(t/3)}
  if(!c.some(Boolean))continue;
  let D=Math.max(Math.abs(c[1]),Math.abs(c[m]),...a.map((x,j)=>Math.abs(c[j]-x*c[j+1]-c[j+2])));
  min=Math.min(min,D);if(D===A-1)count++
 }
 if(count!==F[m+1]-1||min!==A-(count>0?1:0))throw Error("mismatch");checked++
}
for(let m=1;m<=5;m++)for(let z=0;z<6**m;z++){
 let t=z,a=[];for(let i=0;i<m;i++){a.push([3,-3,4,-4,5,-5][t%6]);t=Math.floor(t/6)}run(a)}
console.log(checked)
```

## 5. Archive roots and proof boundary
- [Clock factorial inverse under shared poles](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/tournament-clock-budget-bridge-factorial-finite-inverse.md) preserves marked finite candidate sets even when scalar poles collide. Here the carry coordinates likewise keep the exact finite collision register.
- [Mondrian Pell Stern-Brocot budget frontier](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/mondrian-pell-frontier-log-statistics-and-uniform-cutoff-law.md): convergent recurrences encode exact aspect cutoff; here they also give an integral kernel and a first-collision height.
- [Collatz short antiperiod obstruction](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/shannon-principia-collatz-short-antiperiod-complete-finite-closure.md): sign-separated bands may rule out actual trajectories, while formal cancelled digit vectors alone do not imply a legal trajectory.
- Peer Shannon's fixed-weight scalar score coefficient recurrence is another exact optimization of a marked integer budget; our result instead computes collisions in integer continuum convergents.

Next: incorporate the source's affine digit constraints depending on block lengths so that an arbitrary bounded carry cannot be placed. The alternating-separator source proof still applies; no new mortality algorithm, counterexample, Collatz proof or independent formal check is asserted.
