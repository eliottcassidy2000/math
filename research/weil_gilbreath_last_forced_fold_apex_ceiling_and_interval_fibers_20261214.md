# A last-fold ceiling on terminal replacements, with a complete interval solver

**Scope:** one terminal gap changes; all earlier gaps are literally fixed. For the finite prime replay below, the fixed prefix is the true consecutive-prime prefix starting at 2. The replacement is any positive integer in the indicated class and is not required to be prime.

The [one-gap observer](https://github.com/eliottcassidy2000/math/blob/518a44bb88b7a03a7ec17d9a893bf8c99afe3134/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md) uses the **first** forced negative fold to bound the launch. Retaining the **last** such fold instead bounds the **output**, often by a much smaller number. This gives a candidate-free extension of the [16,384-depth upper-bit census](https://github.com/eliottcassidy2000/math/blob/d449722946c26fa1151dd64f767182ba875995be/research/gilbreath_single_terminal_gap_all_higher_precision_census_20261214.md), and an exact interval algorithm where the ceiling is not decisive.

## Two distinct bounds from the same marked path

Fix previous right-edge drivers A_0,…,A_(n−1)≥0 and reference arrival z_0=g. The desired situated chart is fixed except the changed edge, which is the chain z_(t+1)=|z_t−A_t|. A proposed arrival must reproduce all z_t residues mod H. If the reference comparison at t is negative and 2z_(t+1)≠0 mod H, then the replacement comparison must also be negative: otherwise its output residue would be the negative of the prescribed z_(t+1). Call these *forced negative* sites.

If the first such site is f, every matching arrival x obeys x<Σ_(t≤f) A_t by the usual fold inequality. But if the last such site is l, every matching apex is at most

    max(A_l, A_(l+1), …, A_(n−1)).

Indeed at l the new value is A_l minus a nonnegative input, and a later fold |v−A| is at most max(v,A). One must allow equality in this bound since a fold input can be zero. In the prime-2 setup the apex is positive odd. When the cap includes at most one member of the observed apex residue class, the integer apex is forced. This test does not enumerate any displacements, candidates or primes.

If H=8 and the true apex is 1, the easy targets are output ceilings 1 or 2. In particular for a final positive comparison from a wall value of 1 to another 1, the preceding even value must be 2. Suppose the drivers before the final wall form a suffix in {0,2}, with K occurrences of 2, and the actual half-height entering that suffix is e. The even folds apply u↦|u−1| exactly K times. Ending at half-height 1 means either e=K+1 (all those folds forward), or 0≤e<K with e≡K+1 mod 2. The latter case forces a negative 2-driver comparison at even input zero, with output 2, detected mod 8. The remaining drivers then give ceiling 2. This is a finite suffix criterion, not a proof that true prime arrivals always meet it.

## Candidate-free prime replay to depth 32,768

For H=8 at every depth 1,…,32,768 the true apex is 1 in the replay. There are exactly two depths with no forced negative comparison: 1 and 3. In all the other cases the ceiling is **1 at 16,361 depths** and **2 at 16,405 depths**. Therefore every positive even terminal replacement preserving the full mod-8 chart has exact apex 1 at all those 32,766 depths; requiring the source mod 16 is unnecessary there. At depths 1 and 3 the respective original gaps are 2 and 4, and their driver lists are (1) and (2,0,1). Every positive arrival in the original residue modulo 8 is already on the affine branch, so fixing the input modulo 2H forbids the higher-bit alias there as well. This certifies absence of such single-gap aliases at **all** binary precisions H≥8 on this finite range. It does not say that at depths 1 and 3 the integer apex is bounded.

The in-place replay uses O(N) storage and O(N²) simple comparisons for the genuine prime array, with **no** trial-gap enumeration:
~~~js
const N=32768, limit=500000, composite=new Uint8Array(limit+1),p=[];
for(let x=2;x<=limit&&p.length<N+2;x++)if(!composite[x]){
 p.push(x);if(x*x<=limit)for(let y=x*x;y<=limit;y+=x)composite[y]=1;
}
if(p.length!==N+2)throw Error("sieve");
const u=new Int32Array(N+1),last=new Int32Array(N+1).fill(-1),ceil=new Int32Array(N+1);
for(let j=0;j<=N;j++)u[j]=p[j+1]-p[j];
for(let t=0;t<N;t++){
 let a=u[0];if(a!==1)throw Error("wall");
 for(let j=1;j<=N-t;j++){
  const x=u[j], s=x-a, n=t+j;
  if(s<0&&(-s)%4){last[n]=t;ceil[n]=a;}
  else if(last[n]>=0)ceil[n]=Math.max(a,ceil[n]);
  u[j-1]=Math.abs(s);a=x;
 }
}
if(u[0]!==1)throw Error("last wall");
const clear=[],counts=[0,0,0];
for(let n=1;n<=N;n++)if(last[n]<0)clear.push(n);else{
 if(ceil[n]<1||ceil[n]>2)throw Error("ceiling");counts[ceil[n]]++;
}
if(clear.join()!=="1,3"||counts[1]!==16361||counts[2]!==16405)throw Error("census");
~~~

This small ceiling is not a consequence of anchored integer positivity or an earlier wall of ones alone. For an explicit hostile tape, fix the prefix

    (1,2,4,2,4,8,20,54,134,296,106,342,726,1482,3040)

and compare terminal gaps 2296 and 3800. The true prefix wall and the first completion's wall are all 1. Both completions have the same top residues mod 16 and the entire chart mod 8, but the second completion's apex is 9. The driver list is (3040,1558,802,430,206,84,46,36,16,14,6,4,2,2,1). The first forced negative site gives cutoff 4597, so even the larger completion is on a **bounded**, not an affine unbounded, branch. Replay each gap by nested absolute values; only the last diagonal can differ. These are even integer gaps after the anchor, not a prime packet.

## Exact progression intervals, also with the input high bits pinned

Let Q be a multiple of H. Restrict launches to an arbitrary finite interval and one class mod Q. At each stage keep the exact set of attained heights by residue mod Q as disjoint arithmetic progression intervals with step Q. Split each input progression at A_t (use x<A_t and x≥A_t), then apply x↦±(x−A_t) on those two pieces. Discard a whole image piece if its residue mod H disagrees with the reference child. Merge outgoing pieces in the same residue whenever no step-Q gap separates them. This is exact by induction, since each branch is an affine bijection on its piece.

At most Q/H residue classes are occupied on any given stage. Within each class at most one disjoint interval can cross A_t, so a stage increases the number of intervals by at most Q/H. In each output class there are at most two incoming residue classes, one per slope. Their image lists are sorted (reverse the negative one) and merge linearly. Thus there are O(1+nQ/H) intervals at any stage and O(n+n²Q/H) elementary interval work overall, independent of the cap's numeric size. Here the operation count uses sparse occupied classes and constant-time residue arithmetic, or deterministic sorting with an additional logarithmic factor to collect the residue classes; if Q/H is fixed one may index the live classes directly. The single-class case Q=H is sharper: the image always remains a single progression interval. Indeed when the two slopes agree in residue and both sides occur, their nearest-to-zero images are equal (half-step pivot) or one is zero and the other is one step (integer pivot). If the residues differ only one side survives. So at chart precision alone the algorithm is linear in n.

The high-bit-pinned case Q=2H can genuinely need multiple intervals **in one residue**, even for drivers even before the final odd driver. Take H=4, Q=8, drivers (50,62,70,14,3), reference launch 102, and the input interval [102,230]. The attainable apices are 3,7,11,15,23,31,39,43,47,51; the residue-3 progression has a genuine hole (19 is absent). This is a fold-system witness, not an assertion about prime prefixes. For any exact output condition, testing the upper cap is monotone *as a feasibility question*, so binary search finds the least integer launch without assuming that the wall height is monotone. Primality is a separate test, not inferred from interval membership.

The progression algorithm was independently compared against direct enumeration on 6,000 deterministic finite fold instances with randomized drivers, reference residues and cutoffs. For an all-integer unbounded query, add the ray x>Σ A_t separately; there the output is x−Σ A_t and each chart comparison is affine, so matching the ray either retains the whole requested residue class or discards it.

**Archive transfers:** [odd-wall endpoint checksum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-wall-odd-boundary-gauge-and-endpoint-checksum.md) distinguishes input cutoffs from the signed output; [fixed-interface cooling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-bounded-excess-fast-reset-spectrum.md) suggests locating a final binary suffix and pricing its 2-drivers; [strict lift with fixed residues](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/strict-difference-lift-with-fixed-source-residues.md) separates congruence constraints from exact positive realizations. The finite prime ceiling is a new observation about the real prefix. An all-depth theorem needs arithmetic control on where the last sign is forced, not just a larger symbolic chart or a wheel of congruences.
