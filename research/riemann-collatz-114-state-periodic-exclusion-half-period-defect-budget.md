# Marked half-period defects exclude nontrivial periodic Collatz tapes through 114 DFAO states

**Proved**, conditional on Barina's published finite convergence verification up to 2^71 and the exact outward-rounded arithmetic replay of the grouped residue-height sieve. Extends [Neményi's 80-state bound](https://github.com/eliottcassidy2000/math/blob/932688771939500ad797e8d3f01b692ba330f6d1/research/nemenyi-collatz-periodic-80-state-exclusion-grouped-residue-height-sieve.md) by a new structural invariant of the actual periodic word. The 114 result does not use Baker theory. Also **all** positive nontrivial cycles with just one opposite-half parity disagreement are excluded, without a period bound, using Matveev. No claim about nonperiodic automatic tapes.

## 1. An exact defect budget for periodic automatic words

Let f be any finite-alphabet word of least period r=2^a b, a>=1, b odd, whose normalized MSB binary output automaton has minimal size m. Define its literal opposite-half defect

    K(f)=#{0<=i<r/2 : f(i)!=f(i+r/2)}.

Then **1<=K(f)<=2^(m-a-b)**. In particular equality in the period state budget a+b<=m forces exactly one disagreement, so for binary f the odd count over a period is odd.

Proof uses the quotient by nonempty suffixes, NOT a mistaken Moore minimization without the empty suffix. Take g(n)=(f(2n),f(2n+1)). Its least period is r/2; its minimal state count m' is the number of equivalence classes of the original f states under all positive-length suffixes, by exact continuation equivalence. At least one pair merges (because the two half-separated residues have identical images under either first digit, but differ in output at some position), so m'<=m-1.

For a=1, the positive-suffix classes are exactly residues modulo b: large suffix lengths sweep full periodic blocks and distinguish different residues mod b, while the first digit kills the dyadic factor. Each of the K differing residue pairs needs two separate full states inside a distinct phase. Thus K<=m-b-1+1<=2^(m-b-1).

For a>=2, each differing pair of g can contribute up to two differing pairs of f. If m'=m-1, there is exactly one pair of original states merged by the positive-suffix quotient. Both component differences at the same g pair would force f-addresses 2n and 2n+1 to be in that same positive-suffix class. But adjacent addresses never agree under all positive suffixes: if b>1, their odd residues differ and sufficiently long blocks distinguish them; if b=1, appending a-1 digits reaches opposite halves, and some suffix distinguishes because the period is minimal. Hence in this case K(f)<=K(g). If m'<=m-2 we use K(f)<=2K(g), spending at least one unit of slack. Induction gives the displayed bound for arbitrary alphabets (needed because g takes ordered pairs of symbols). A genuinely eventual-periodic tape's periodic tail can be read with no more states than the original DFAO: choose sufficiently large positive addresses representing each residue; their states distinguish exactly the corresponding tail continuation functions. Thus the budget applies to the tail too.

## 2. Physical Collatz comparison and sharp reciprocal fence

A positive integer cycle of least period r has the same least parity period: identical infinite future bits determine the same integer modulo every 2^k. Let x_i be its named states, h=r/2, and K the number of opposite-half differing bit pairs. Put B=2^71. For a nontrivial cycle all x_i>=B by [Barina](https://link.springer.com/article/10.1007/s11227-025-07337-0).

Let o be the odd count and Delta=r log 2-o log 3 >0. For each i define R_i=x_(i+h)/x_i. The log ratio over h iterations changes by -2 log R_i, since it ends at its reciprocal. In that half exactly K bit mismatches contribute at most K log 3 in total absolute value, and the sum of the absolute remaining logarithmic corrections is at most the total cycle correction Delta. Therefore

    |log R_i| <= (K log 3+Delta)/2 < (K+Delta) log 2.

This uses actual cyclic transport, not a bound on independent orbit samples. If the pair's next L parity bits match before the next mismatch, then |x_(i+h)-x_i|>=2^L by the exact shared-prefix divisibility and distinctness of the cyclic states. Consequently the larger state has reciprocal at most min(B^-1,2^-L), and the smaller at most min(B^-1,2^(K+Delta-L)).

For each L>=0 there are at most K opposite-half pairs at that distance from the next mismatch, since the K disagreement points partition the circular half into K intervals. Summing the larger reciprocal over L gives <=73K/B. For the smaller, use P=71+K+Delta: sum over L<=floor(P) with cap B^-1; the geometric tail contributes <2/B per defect. Hence its bound is (74+K+Delta)K/B. The actual Delta=sum over odd states log(1+1/(3x)) <= one third of the sum of ALL state reciprocals. Thus

    Delta <= K(147+K+Delta)/(3B),
    Delta <= K(147+K)/(3B-K)   if K<3B.

With K<=2^(m-a-b), and cap K<=r/2, this is increasing in the upper bound for K. It can be combined with the grouped residue-price test before needing any automaton enumeration.

## 3. Exact 114-state certificate

Use the 300-bit log enclosures and 40-prefix grouped harmonic bank from the [80-state proof](https://github.com/eliottcassidy2000/math/blob/932688771939500ad797e8d3f01b692ba330f6d1/research/nemenyi-collatz-periodic-80-state-exclusion-grouped-residue-height-sieve.md). For each period cost l=a+b, the largest allowable odd count o makes Delta smallest, so test its outward-rounded largest integer bound hi as in that proof. Retain only periods passing its original grouped test; at total budget m>=l impose the new reciprocal bound with K_upper=min(r/2,2^(m-l)). No odd-period candidate survives the underlying test through these budgets.

At m=114, exactly 3306 period costs examined, 544 basic candidate intervals, 297 grouped survivors across costs <=114, all newly excluded. At m=115, 3364,569,314 respectively, one still survives: cost81, r=3*2^78, K_upper=2^34, Delta lower about .01545053632 and our upper .04166666702. At m114 the same bound uses K_upper=2^33 and is <.010416667. Thus 114 is proved; 115 is an unresolved frontier of this particular test only.

Replay patch: retain the exact original JS through the declaration of budget(o,bank) and append:

```js
let bank=groups(40),candidates=[],tested=0,basic=0;
for(let m=1;m<=115;m++){
 for(let d=1;d<=m;d+=2){
  let e=m-d,r=BigInt(d)<<BigInt(e);tested++;
  let lo=(r*l2lo+bHi-1n)/bHi,hi=r*l2hi/l3lo;
  if(lo<1n)lo=1n;if(hi<lo)continue;basic++;
  let dl=r*l2lo-hi*l3hi,{ub}=budget(hi,bank);
  if(dl<=ub)candidates.push({min:m,d,e,r,hi,dl,ub})
 }
 let left=[];
 for(let c of candidates){
  if(c.e===0){left.push(c);continue}
  let k=1n<<BigInt(m-c.min);if(k>c.r/2n)k=c.r/2n;
  if(k>=3n*B){left.push(c);continue}
  let den=3n*B-k,bound=(sc*k*(147n+k)+den-1n)/den;
  if(c.dl<=bound)left.push({...c,k,bound})
 }
 if(m>=110)console.log({m,tested,basic,raw:candidates.length,left:left.length});
 if(left.length){if(m!==115||left.length!==1)throw Error('frontier');break}
}
```

## 4. All singleton-defect cycles excluded, at ANY period

If K=1, rotate so both halves begin immediately after the two differing steps; their next h-1 bits are identical, with w=(o-1)/2 odd moves. Write A=3^w, C their common nonnegative carry, H=2^h. Label the initial pair x,y so the respective final different steps are even,odd. Then H y=A x+C and H x=3A y+3C+H/2. Elimination gives
    (H+3A)(x-y)=H(2y+1/2).
Thus x>y and x/y<3.5 for y>=1. Common affine maps preserve this ratio upper bound. Initially x-y is a multiple of 2^(h-1); after j common steps with k_j odds, difference is >=2^(h-1-j)3^k_j >=2^w: the remaining h-1-j bits can supply at most that many of the w odds. Both paired states at every position are thus >=2^w/3. The cycle min argument 2^r<=4^o gives w>=(r-2)/4. Therefore Delta<=r 2^(-(r-2)/4).

For r<=10^13, the exact log approximation P/Q=52449289519716/83130157078217 to log2/log3 satisfies |Q log2-P log3| < log3/(2*10^13) (300-bit series intervals certify this, P,Q coprime). Since 0<r<Q, this gives Delta>log3/(2Q). For r<=512 the Barina bound gives Delta<=512/(3*2^71), impossible; for 512<=r<=10^13 the singleton height bound gives Delta<=512*2^(-127.5), also impossible by monotonicity.

For r>=10^13, apply Matveev as in [Bugeaud–Mignotte–Siksek (2006), Theorem 9.4](https://oerior.uniud.it/wp-content/uploads/2018/12/BugeaudMignotteSiksek2006a.pdf#page=21) to 2^r 3^(-o)-1 over Q, with A_1=1,A_2=2. The explicit real-field constant is below 2*10^9, so log(2^r/3^o-1)>-2*10^9(1+log r). The singleton height bound instead gives log(2^r/3^o-1)<=log(2r)-((r-2)/4)log 2. These conflict at r=10^13 and thereafter by monotonicity of their difference. Hence every saturated even period (m=a+b), including the first unresolved 81-cost period, is impossible for a nontrivial integer cycle at any length.

The following check can be inserted after the original 300-bit l2,l3 enclosure:
```js
let P=52449289519716n,Q=83130157078217n,M=10000000000000n;
let a=Q*l2lo-P*l3hi,b=Q*l2hi-P*l3lo,abs=x=>x<0n?-x:x;
if(2n*M*(abs(a)>abs(b)?abs(a):abs(b))>=l3lo)throw Error('approximant');
```

## Three fresh archive connections

* [October tournament marked path defects and Fermat quotients](https://github.com/eliottcassidy2000/math/blob/a5ed31dc75cd9e40f00a18a7ac24191e92d1f7c8/05-knowledge/results/tournament_path_defects_20261014e.md) retains the actual address action rather than inferring it from an orbit count. Here the marked half-period pair action survives the positive-suffix quotient, and its Hamming defect is precisely what the state-budget slack pays.
* [Balanced-cut common fixed lift height](https://github.com/eliottcassidy2000/math/blob/a5ed31dc75cd9e40f00a18a7ac24191e92d1f7c8/research/balanced-cut-invariant-lift-sharp-height-by-orbit-gcd.md) isolates the height cost of one common marked cyclic comparison rather than a collection of unrelated local lifts. Here the physical ratio of two opposite named orbit sites is bounded by transporting it together through a half period.
* [Euler's matched-prefix height fence](https://github.com/eliottcassidy2000/math/blob/a5ed31dc75cd9e40f00a18a7ac24191e92d1f7c8/research/euler-collatz-repeat-fence-matched-prefix-height.md) supplies the exact shared-block divisibility. Our new step turns the state-budget defect count into a complete distance-to-next-mismatch distribution, charging the whole reciprocal sum instead of only one chosen repeat.
