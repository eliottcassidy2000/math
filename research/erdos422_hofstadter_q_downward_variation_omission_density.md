# Hofstadter Q: a downward-variation budget for permanent omissions

For the original positive-index Hofstadter Q recurrence, suppose it is globally defined. Put M_N=max_{n≤N}Q(n), R_N=Σ_{4≤n≤N}max(0,Q(n−1)−Q(n)), and G_N=#{4≤n≤N:Q(n)<Q(n−1)}. Write E_N for the number of values in [1,M_N] not visited by time N. Then for every legal prefix with N≥3,
```
7 E_N + 6 R_N + 12 G_N + 7 ≥ M_N.
```
Let ρ=limsup R_N/M_N. If ρ<1/25, the globally omitted values have lower density at least
```
(1−25ρ)/(7(1−ρ)).
```
In particular sublinear cumulative downward variation relative to the running maximum implies lower omission density at least **1/7**. This includes an eventually nondecreasing tail but does not require one. Neither legality nor the required bound on downward variation is established for the original sequence; [Erdős #422](https://www.erdosproblems.com/422) remains open.

The input is [Euler's two-address slow-window obstruction](https://github.com/eliottcassidy2000/math/commit/45b2d1f82d5f4831c8def690d96ea2a5e1d3a583). The [stopped parent-drift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b9b0fc7ffa11abdd45d6b9ba42f1d5e99e10eddf/abstract-concepts/gauss-stopped-parent-drift-sparse-jump-cost.md) motivates charging each actual address transition rather than an interval maximum. This differs from the [finite-period exclusions](https://github.com/eliottcassidy2000/math/commit/c5763b48bc5b53a161cecbd42e7a8ea6abba0016): the argument has no periodicity hypothesis.

## A slow run contributes at most five new upward steps

Set D_n=Q(n)−Q(n−1), a_n=n−Q(n−1), b_n=a_n+D_{n−1}. The addresses advance by 1−D_{n−1} and 1−D_{n−2}, respectively. Comparing two successive recurrence rows gives:
```
previous two D    next D, at n
11                0
00                2D_(a_n)
10                D_(a_n)
01                D_(a_n+1)
```
The 01 rule uses the marked **right** parent, since the left stalls and the right advances.

On a run of increments from {0,1}, the 00 rule makes all increments zero from the first 00 onward. Before it there are no adjacent zeros and no 111. If six ones occur, take the shortest subword from the first of those six to the sixth. It has either at least four runs of ones, or exactly three double ones. With four runs, the first ones after three consecutive separating zeros force three consecutive parent differences to be 1: each uses the 10 rule and the marked address advances exactly once between these reads. In the other case the word is 11011011. The first ones after its two separating zeros force 1 at two consecutive parent addresses, and its last 1 uses the 01 rule, forcing 1 at the next address. Both cases give 111 at the parents, forbidden by the 11 rule. All comparisons are at legal rows; for the original prefix D_2=0 and D_3=1 also exclude a triple straddling the lower endpoint. Five is attainable locally: the original legal increments at n=3,…,9 are 1101101.

## Count holes separately from repairs

Starting from Q(1),Q(2),Q(3)=1,1,2, let U count unit increases, F count jumps of at least two, and J be the sum of their excesses D_n−1. There are at most F+G_N+1 slow runs, so U≤5(F+G_N+1). The total distinct visited count S_N satisfies
```
S_N ≤ 2+U+F+G_N ≤ 7+6(F+G_N).
Q(N) = 2+U+F+J−R_N.
E_N = M_N−S_N ≥ J−R_N−G_N.
```
Since F≤J, substituting the last bound into M_N=E_N+S_N proves the finite inequality.

A globally defined positive Q is unbounded: if bounded, all parent addresses tend to infinity, and its eventual integer minimum m≥1 would satisfy m≥2m. Also Q(N)≥M_N−R_N since the fall from any earlier maximum costs downward variation. Fix ρ<η<1/25. At every sufficiently late index, Q(N)≥(1−η)M_N and the finite inequality gives E_N≥(1−18η)M_N/7−1, using G_N≤R_N. For an integer X, stop just **before** the first index with M_N>X/(1−η). From that crossing on there can be no further visit to [1,X], regardless of overshoot. With M the preceding running maximum and E its hole count, permanent omissions up to X are at least E+X−M: if M≤X the tail interval is all missing; otherwise at most M−X holes belonged above X. Since M≤X/(1−η), this is at least X(1−25η)/(7(1−η))−1. Let η decrease to ρ.

## Finite replay

The proof is symbolic. The following checks the finite inequality and local five-unit cap on the actual legal prefix through 3,000,000, not global legality or the hypothesis on ρ. In fact the observed ratio is large: at the end of this prefix, R=24,958,613,001 and M=1,538,994, so R/M≈16,217.5. The raw-variation criterion is a sufficient structural test, not an empirical estimate suggesting a small ρ for the original sequence. The distinct-value ledger at the same horizon has 1,428 first visits that set a record, 1,296,973 first visits below an existing record, and 240,593 still-unvisited values. These three counts add to the running maximum.

```js
const N=3000000,Q=new Int32Array(N+1),seen=new Uint8Array(N+1);
Q[1]=Q[2]=1; seen[1]=1; let M=1,S=1,R=0,G=0,u=0,umax=0,A=1,B=0;
for(let n=3;n<=N;n++){
 const a=n-Q[n-1],b=n-Q[n-2];
 if(Math.min(a,b)<1||Math.max(a,b)>=n)throw Error("legality "+n);
 Q[n]=Q[a]+Q[b];if(!seen[Q[n]]){if(Q[n]>M)A++;else B++;seen[Q[n]]=1;S++;}M=Math.max(M,Q[n]);
 if(n===3)continue;
 const d=Q[n]-Q[n-1];
 if(d<0){G++;R-=d;}
 if(d===0||d===1){u+=d;umax=Math.max(umax,u);}else u=0;
 if(u>5||7*(M-S)+6*R+12*G+7<M)throw Error("bound "+n);
}
if(A!==1428||B!==1296973||M-A-B!==240593)throw Error("record versus repair");
if(R!==24958613001||M!==1538994||G!==1499623)throw Error("variation calibration");
if(Array.from(Q.slice(3,10), (v,i)=>v-Q[i+2]).join("")!=="1101101")throw Error("five-unit witness");
```
