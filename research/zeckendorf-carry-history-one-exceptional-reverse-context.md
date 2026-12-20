# Joint Zeckendorf carry histories and exact reverse prediction

Use α=(√5−1)/2, T(E)=2E modulo 1 and a Lebesgue-uniform phase. Represent a point uniquely by E in (α−1,α], ignoring endpoints of measure zero. Define c_j(E)=floor(α−2^jE) and X_t=(c_1(T^t E),…,c_K(T^t E)). This is the named signed carry observation. Time advances the phase, not the consecutive-prime index.

## What a whole word remembers

The canonical lift satisfies E_next=2E+c_1(E). Consequently
    c_j(E_next)=c_(j+1)(E)−2^j c_1(E).
This identity computes later labels from the original carries and, in reverse, recovers one extra original carry from each later label. Thus an n-word of depth K is in bijection with a single chamber of depth L=K+n−1; it is exactly equivalent to n+K−1 consecutive first signed carries. The cuts of that chamber are C_L=∪_(j=0)^L T^(−j){α}. Irrationality makes the levels disjoint. On the chosen lift each signed carry is nonincreasing, so different intervals cannot regain the same named tuple. There are 2^(K+n)−1 words, with probabilities their lengths.

On parity, c_j(E_next)=c_(j+1)(E) mod 2. First-carry parity partitions the circle into the two branches of doubling over the cut at α; each branch has half the uniform measure and maps bijectively to the circle up to endpoints. Its time sequence is independent fair bits, so projecting X_t to parity gives the shift window with one new bit per time. An injective marked tournament encoding preserves the signed-history law; an unmarked quotient may collapse it.

## Reverse forecast: exactly one exceptional context

Suppose we predict X_0 from X_1,…,X_m, m≥1. The future word specifies a chamber J of depth K+m−1 for the phase at time 1. Its two half-preimages each have conditional probability 1/2. Within either half-preimage no additional time-zero cut is available except the original α: all others are already preimages of the future chamber's cuts. Exactly one J, the one containing Tα, is exceptional. Its half-preimage containing α is cut into lengths a,b>0, giving three possible preceding labels with probabilities (1/2, a/[2(a+b)], b/[2(a+b)]). For all other future words there are exactly two equally likely predecessors. The labels really are distinct, by the signed-carry reconstruction.

Writing δ_L=(a+b)h₂(a/(a+b)) for L=K+m, the exact conditional entropy is 1+δ_L. Stationarity gives the same conditional entropy for forward prediction with m past labels (it does not assert the same per-word law forward). Because the fine pullback grid already has spacing 2^(−L), 0<δ_L≤2^(−L). The entropy rate is 1 bit and every finite context still has positive excess, proving the full observed-label process is not Markov of any finite order. Remarkably optimal top-one reverse guess success is exactly 1/2 for every future word; the average success of listing the best two guesses is exactly 1−min(a,b). Thus a coarse prediction score can miss memory detected by likelihood or entropy. For L=1,…,5 numerical δ values are 0.479709, 0.149870, 0.077081, 0.048085, 0.019751 bits; these numbers are explanatory only. The whole-word entropy statement is an extension of the known one-time partition recursion, not a new derivation of that recursion.

## Scope and what to test on primes

Kaczynski’s one-time entropy recursion: https://github.com/eliottcassidy2000/math/blob/112a6bb559b257abe312fe769a55e2dae69b5706/research/zeckendorf-carry-gap-sparse-moment-recursion.md
Six-flank sieve: https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-zeckendorf-near-log-carry-chamber-sieve.md
Actual-prime control: https://github.com/eliottcassidy2000/math/blob/77f9480951b4674ecb3d96507e50d5408c5034c3/research/gilbreath-shared-actual-prime-shortest-two-tape-switch.md gives a finite one-skipped-prime switch with identical local gaps in each first carry chamber. Separately https://github.com/eliottcassidy2000/math/commit/1de0f80b1100a89d7dc3e70beb1465c1f1e94540 proves only the shared-chamber logarithmic span lower bound for actual prime labels, not a matching consecutive-prime construction. https://github.com/eliottcassidy2000/math/blob/77f9480951b4674ecb3d96507e50d5408c5034c3/research/heraclitus-gilbreath-relative-prime-correlation-and-actual-adjacency.md makes stronger prescribed-shape realization conditional on actual tuple correlations.
Anchored-wall distinct obligation: https://github.com/eliottcassidy2000/math/commit/abb7afa05fcd7d80b6175cda34308b3c684d4ae8

The sieve applies to complete words through K+n−1≤(1−ε)log₂X at the stated cutoff by the chamber bijection. It is a rough-flank result. Its uniform relative error need not resolve δ. On actual primes, record named histories/branch alongside the certified true-successor event. In particular test whether an observed discrepancy exceeds the geometric reverse boundary mixture when the phase, marked hole, and common enclosing interval are held fixed. This is a model control, not a new prime estimate or a Gilbreath proof.

## Exact finite replay

Carry words checked for the 36 pairs with K,n≥1 and K+n−1≤8. Endpoints and floors are compared exactly as a+bα; floating point only supplies a starting guess for an integer floor that is then corrected.

```js
const alpha=(Math.sqrt(5)-1)/2;
function cmp([a,b],[c,d]){
  const A=2n*(a-c)-(b-d), B=b-d;
  if(A===0n)return B>0n?1:B<0n?-1:0;
  if(B===0n||(A>0n)===(B>0n))return A>0n?1:-1;
  return A*A>5n*B*B?(A>0n?1:-1):(B>0n?1:-1);
}
function floorExact([a,b],den){
  let n=BigInt(Math.floor((Number(a)+Number(b)*alpha)/Number(den)));
  while(cmp([a,b],[n*den,0n])<0)n--;
  while(cmp([a,b],[(n+1n)*den,0n])>=0)n++;
  return n;
}
for(let K=1;K<=8;K++)for(let n=1;K+n-1<=8;n++){
  const L=K+n-1,Q=2n**BigInt(L),D=2n*Q;
  let cuts=[];
  for(let j=0;j<=L;j++){
    let step=2n**BigInt(L-j);
    for(let h=0n;h<2n**BigInt(j);h++)cuts.push([h*step,step]);
  }
  cuts.sort(cmp);
  cuts.push([cuts[0][0]+Q,cuts[0][1]]);
  let W=new Set;
  for(let i=0;i+1<cuts.length;i++){
    let a=cuts[i][0]+cuts[i+1][0],b=cuts[i][1]+cuts[i+1][1];
    while(cmp([a,b],[0n,D])>=0)a-=D;
    let w=[];
    for(let t=0;t<n;t++){
      for(let j=1;j<=K;j++){
        let Z=2n**BigInt(j);w.push(floorExact([-Z*a,D-Z*b],D));
      }
      const c=floorExact([-2n*a,D-2n*b],D);a=2n*a+c*D;b*=2n;
    }
    W.add(w.join(','));
  }
  if(W.size!==2**(K+n)-1)throw Error([K,n,W.size]);
}
```
