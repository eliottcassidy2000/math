# A discrete critical-escape profile for Gilbreath folds

Inspired by [Bayraktar's stage formula for critical escape](https://arxiv.org/html/2612.01919v1#S5), attach a nonnegative multiplicity to *every real output level* of a Gilbreath boundary update. This is not a polynomial Julia set argument. The result gives exact signed critical mass, conserved marked mass, and a sharp support radius. It does not prove the infinite prime assertion.

## The excess-fiber law

Start on the real ray: F_0(x)=x, F_j(x)=|F_{j−1}(x)−d_j| with nonnegative integer drivers. At a positive noninteger y define E_j(y)=#{x≥0:F_j(x)=y}−1. All breakpoints of F_j, and their values, are integers, since its linear pieces have slopes ±1 and integral intercepts. The common all-forward tail has one preimage of every sufficiently high y. A fold gives
```
E_j(y)=E_{j−1}(d_j+y)+[y<d_j] (1+E_{j−1}(d_j−y)).
```
In particular E_j≥0. As a measure E_j(y)dy is precisely the sum of the length measures of [0,d_i], each pushed forward through the suffix folds d_(i+1),…,d_j. The marked source mass is d_i, charged once even if its descendants land on top of each other; there is no attenuation because every local slope has absolute value one. Consequently the total excess mass is S_j=Σ_(i≤j)d_i. This is an exact discrete counterpart to accounting for escape by stage; unlike complex critical escape, the unmarked contributions can cancel on reduction mod 2.

## Exact top of the excess and the surviving XOR bit

The positive support (ignoring integer levels) is the whole interval (0,R_j), where
```
R_0=0,   R_j=max(d_j,R_(j−1)−d_j)
R_j=max(0, max_(1≤i≤j)(d_i−Σ_(i<k≤j)d_k)).
```
Indeed the preceding interval folds to an interval, and the newly inserted source [0,d_j] fills any gap between that image and 0. This proves exact support, not a union-bound estimate; R is the boundary of the potential multi-preimage levels for all hypothetical real inputs. It also gives the reverse complete-sequence criterion: R_j≤1 iff each driver is at most 1 plus the sum of all drivers that follow it.

By counting crossings of a level on the entire ray, the parity of the *total* fiber is 1 iff the ray starts below y. Any pair of internal crossings cancels, and the far endpoint lies above y. Hence
```
E_j(y) mod 2 = [0<y<F_j(0)].
```
In particular when R_j≤1 all excess mass is on the one unit band and F_j(0)=S_j mod 2. More generally, for a suffix of binary drivers with w ones, E_final(y)=E_before(y+w) for y>1: the small inserted masses never enter the hot levels. The support criterion is stronger than the endpoint parity test, because fibers with excess an even integer can persist above a cold endpoint.

## Signed critical heights cannot be replaced by their unsigned sum

Let sigma be the initial right slope, and let M and m be the multisets of heights of interior strict maxima and minima. Moving a level downward from infinity adds two preimages at a maximum and removes two at a minimum. The endpoint contributes −sigma below F_j(0). Integrating this rule gives
```
2(Σ M − Σ m) − sigma F_j(0) = S_j.
```
The unsigned sum can have quadratic size even when S_j is linear in the geometric width. Use the drivers (N/2,N/4,…,1,N), N=2^k. Before the last fold the sawtooth has one turn at every integer 1,…,N−1, at height 0 or 1. This follows by halving the range of each monotone ramp at every step; the last of these turns is a minimum. The final fold flips those turns to heights N and N−1 and adds one height-zero minimum at 2N−1. The unsigned sum is N(N−1)−(N/2−1) with S=2N−1. Conversely all turns are integers in (0,S] with heights at most S−x, since F(S)=0 and F is 1-Lipschitz, giving the universal O(S²) bound. Thus a signed critical budget can be far smaller than an unsigned critical-height budget.

The radius condition recovers the earlier [exact full-height-one suffix basin](https://github.com/eliottcassidy2000/math/blob/a4908fdaa3a70ea905474865d663562e81a4ce16/research/gilbreath_exact_suffix_budget_full_height_one_basin_20261214.md). Its new level-measure interpretation complements [Euler's compact-window critical-lineage ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/db3ee808bbd4d95d9b380f4974ad033387947926/cards/marked-ray-escape/gilbreath-parreau-widom-critical-lineage.md): Euler tracks actual bends and their launch counts; the ray calculation accounts for every level and separates signed and unsigned costs. In the unit-radius case the entire real map on [0,S] is the triangular wave dist(x−S,2Z), not just a parity prediction at the integer endpoints. Indeed [0,S] maps into [0,1] (otherwise the all-forward tail supplies a second high-level crossing), and each integer cell has slope ±1, with F(S)=0.

## Consecutive-prime check and next target

Start at prime 3. Use the positive half-gaps as the input row; on each extension set d_1 to the new half-gap and let the remaining drivers be the previous right-edge entries in order of increasing depth. F_j(0) is exactly the new apex on that normalized array. I replayed the exact support recurrence on the first **8,192** nonempty prefixes, ending at prime **84,053**. Every one had R=1. On the first 1,000 prefixes I independently computed every multiplicity band by the displayed recurrence, checking its support, exact mass and endpoint parity. This is finite evidence of the stronger support condition, not just verification of the apex. It connects to the earlier [last-reflection hot-site formula](https://github.com/eliottcassidy2000/math/commit/21f16d3) by identifying the positive remainder as the support boundary of a whole level measure.

A suitable infinite statement would prove that every right edge of the actual prime-gap triangle obeys the reverse complete-sequence condition, and that each incoming half-gap fits its predecessor's total edge budget plus one. The plain condition is not inductive over arbitrary integer tapes: old edge (2,1) passes and seed 3 fits, but the new edge (3,1,0) fails at its first coordinate. Thus the prime argument must constrain the *new edge's* budget or pair its hot excess on the offending levels. The profile separates those two tasks exactly.

## Truncated replay of 3,785,084 actual prime prefixes

Only the first 192 entries of each right edge need be stored. Inductively every omitted older driver is 0 or 1. If the measured R at row 191 is at most 1, so is the current endpoint height, and all later binary drivers keep both values at most 1. This is a proof of the discarded rows in the finite replay, not an assumption about them. At short orders use the full available edge.

The code below certified **3,785,084** consecutive prefixes through **63,999,979**, with no failure. The deepest occurrence of a radius above 1 *within* an update was row **169**, at prime **20,831,803**; the excess there cools before the stored cut. The row number is zero-based, with the new half-gap at row 0. This extends the numerical certification to the full band profile, not just the apex.

```js
const limit=64000000, K=192, composite=new Uint8Array((limit+1)>>1);
for(let p=3;p*p<=limit;p+=2)
  if(!composite[p>>1])
    for(let j=(p*p)>>1;j<composite.length;j+=p) composite[j]=1;
let old=new Int32Array(K), row=new Int32Array(K);
let last=3, n=0, maxBadRow=0, maxAt=0;
for(let p=5;p<limit;p+=2) if(!composite[p>>1]){
  let h=(p-last)>>1, R=h, bad=R>1?0:-1, k=Math.min(n,K-1);
  row[0]=h;
  for(let i=0;i<k;i++){
    const d=old[i];
    h=Math.abs(h-d); row[i+1]=h; R=Math.max(d,R-d);
    if(R>1) bad=i+1;
  }
  if(R>1 || h>1) throw Error(JSON.stringify({p,n,R,h}));
  if(bad>maxBadRow){ maxBadRow=bad; maxAt=p; }
  [old,row]=[row,old]; last=p; n++;
}
console.log({n,last,maxBadRow,maxAt});
```
