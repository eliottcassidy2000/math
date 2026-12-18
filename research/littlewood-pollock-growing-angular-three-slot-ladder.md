# Three-angle blocks make the fixed-moment Pollock ladder sublogarithmic

This extends [Euler's bounded-gap ladder](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md). A fixed seven- or eight-slot bank has a fixed effective radix. A three-slot bank whose radius grows with the interval has an unbounded radix.

**Result.** For arbitrarily prescribed length M tending to infinity, one can cover a consecutive interval of length M by sums of centered tetrahedra T(x)=(x³−x)/6 with (3+o(1)) log M/log log M or fewer positive, distinct named indices per sum. Both the sum and the sum of squares of the indices are constant across the interval. The sum of the indices is O(M^(1/3)) with an absolute constant. The interval starts at a constructed height, not at 1; this does not bound the number of pieces in Pollock's conjecture.

## Three pieces, one angular coordinate

Take an integer t≥40. Put z=t+i√3, θ=arg z, R=(t²+3)^t, B=4R. At j=0,...,2t form
     
    A+i√3 C = z^j conjugate(z)^(2t−j).
    (x,y,w) = (B+2A, B−A+3C, B−A−3C).

Every point has A²+3C²=R²; all three indices lie in [2R,6R]. Their first two moments are 3B and 3B²+6R². Their T-sum is
     
    (B³−B)/2 + 3BR² + D,  D=A(A²−9C²) = R³ cos(6(j−t)θ).

Keep only |D|≤R³/2. Equal indices would mean C=0 or A=±C, so the imaginary part of (A+i√3 C)^3 would vanish and |D|=R³. Thus every retained triple is distinct. The grid of angles 6(j−t)θ covers [π/3,2π/3] with step 6θ≤6√3/t and margins exceeding one step. On that subarc cos is decreasing and 1-Lipschitz, and its endpoint values are ±1/2. This subchain misses either endpoint by at most 6θ R³; its width is at least (1−12θ)R³≥R³/2 for t≥42 (for t=40 use the exact replay below). Its gaps are at most 6θ R³; including all other retained digits only fills the middle and can extend either end by at most another 6θ R³. Consequently the full chain has width R³/2≤W≤R³ and maximal gap g≤24R³/t. Its effective radix is at least 1+t/48.

Scaling all indices by s and translating them by h changes the *differences* of T-sums by the common multiplier s³: lower terms after expansion are fixed by the two moments and the common slot count. At an extension, take h equal to the preceding maximum index. Every new index is strictly above all old ones.

## Choose the bank after reading the current width

Start with a fixed sufficiently wide distinct-index interval from the eight-slot overlap construction. This is a fixed startup, independent of the requested M. For current width L, use t=floor(log L/(12 log log L)). For large L, R³=(t²+3)^(3t)=L^(1/2+o(1)), so W≤L and g≤L. For s=floor((L/g)^(1/3)), the copies of the current interval at consecutive digit shifts overlap. The new width is L+Ws³ ≥ L(1+t/384). If that overshoots M, use the smallest s giving width at least M, still satisfying gs³≤L. Since W≤L<M at the last stage, ceil(u)³≤8u³ for u≥1 shows that the terminal width is O(M) (also when u<1, take s=1). Trim to exactly the required length.

With y=log L, each nonfinal step raises y by at least log y−log log y−O(1). Up to y=log M/(log log M)^2 the number of steps is O(log M/(log log M)^2), by at least doubling L after fixed startup. Above that threshold a step adds at least (1−o(1)) log log M to y until the terminal width O(M). Each step spends three slots. All moments remain constant across the final interval, since each constituent bank has constant moments.

The j-th added block has maximum at most the previous maximum plus 6sR, and sR≤(2Ws³)^(1/3). Each increment is therefore O(L_new^(1/3)). All nonfinal widths at least double, so summing the maxima of the blocks is O(M^(1/3)): in the double sum each earlier increment is counted once per later block, and the geometrically decaying weights times their distances are summable. The final step adds only one term of this order. This index exponent is optimal for any interval of length M, since the total of the cubes is bounded by the cube of the total index.

## Replay

The finite checks below use exact integer arithmetic, not floating angle comparisons. Results (t, distinct outputs, W/g rounded down to four places) include (100,30,19.6335), (400,120,55.1076), and (800,242,212.4374). The proof only needs a linearly increasing lower bound and uses t≥42.

```js

function block(t){
 const T=BigInt(t), N=T*T+3n,R=N**T,B=4n*R;
 let a=1n,b=0n;for(let j=0;j<2*t;j++)[a,b]=[T*a+3n*b,T*b-a];
 const out=new Set();
 for(let j=0;j<=2*t;j++){
  if(a*a+3n*b*b!==R*R)throw Error("norm");
  const w=a*(a*a-9n*b*b);
  if(2n*w>=-(R**3n)&&2n*w<=R**3n){
   const I=[B+2n*a,B-a+3n*b,B-a-3n*b];
   if(new Set(I).size!==3||I.reduce((u,x)=>u+x*x,0n)!==3n*B*B+6n*R*R||
       I.reduce((u,x)=>u+(x*x*x-x)/6n,0n)!==(B*B*B-B)/2n+3n*B*R*R+w)throw Error("moment");
   out.add(w);
  }
  const A=(T*T-3n)*a-6n*T*b,C=2n*T*a+(T*T-3n)*b;
  if(j<2*t&&(A%N||C%N))throw Error("divide");
  [a,b]=[A/N,C/N];
 }
 const v=[...out].sort((x,y)=>x<y?-1:x>y?1:0);
 const W=v.at(-1)-v[0];let g=0n;for(let i=1;i<v.length;i++)if(v[i]-v[i-1]>g)g=v[i]-v[i-1];
 if(2n*W<R**3n||g*T>24n*R**3n)throw Error("width/gap");
 return [t,v.length,Number((W*10000n)/g)/10000,R.toString().length];
}
for (const t of [40,50,100,200,400,800]) console.log(block(t));
```

The graph distinction is the same as for the two-step Moore comparison: a fixed bank gives local overlap, but the global index budget needs a geometric estimate across *all* stages. This construction gives that estimate, at the cost of a growing number of stages. It is a fixed-moment translated-interval result, not a bound on the five-piece defect set.

## Two transfers from the follow-up discussion

**Octahedra.** By [Hardy's transfer](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md), O(x)=(2x³+x)/3=4T(x)+x. Shift the entire tetrahedral bank by 5 before the transfer, leaving its differences unchanged and reserving indices 1,2,3,4. Adding the appropriate one of O(1), O(2), O(3), O(4) gives all four phases and hence a consecutive octahedral interval of width 4M−O(1), with distinct indices and one extra slot. The single fixed first moment must be relaxed: since O(x)≡x (mod 4), at least four first-moment classes are necessary to cover an interval spanning all residues. This uses exactly four, not a single common moment across the four phases.

**Growing common-scale marks.** In the [marked-scale extension](https://github.com/eliottcassidy2000/math/blob/158a53c0c453d46a1062818ce62121a4e53fd43a/research/pollock-six-slot-fiber-ladders-and-crt-marked-scale.md), one positive dilation must satisfy all compatible CRT marks. The angular bank absorbs a growing combined modulus P≤L^(1/6−ε) for any fixed 0<ε<1/6. Indeed g≤W≤L^(1/2+o(1)), so P=o((L/g)^(1/3)); choose the largest allowed dilation below the cap, losing at most P from the unmarked scale. At the final step the smallest allowed scale above the target's cube-root cutoff overshoots by at most one modulus; P³W=o(L) keeps the terminal width O(M). The coefficient 3 in the slot upper bound and cube-root index cost survive. This is a sufficient modulus range, not an optimal CRT exponent.
