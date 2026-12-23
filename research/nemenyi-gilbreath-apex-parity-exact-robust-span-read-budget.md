# Exact interval-read budgets for robust Gilbreath/Rule90 apex parity

This extends correlated contiguous-span reads for Gilbreath with a different target: not every raw gap, but *the named apex bit*. For N input bits (known lower bucket offsets may be added), let w∈{0,1}^N be any desired linear parity, R the number of contiguous one-runs in w, and m=2E+F+1 the distance needed for E adversarial wrong integer reports and F announced erasures.

The exact nonadaptive **distinct interval read** budget is
[
\boxed{
B(N,R,m)=
\begin{cases}
0,&R=0,\\
Rm,&1\le m\le 2R-1,\\
2Rm-R(2R-1),&2R\le m\le N,\\
\infty,&m>N.
\end{cases}}
]
When repeated reads are permitted the minimum is simply Rm. Noiseless adaptive interval-reading also needs exactly R in the worst case. These bounds are for exact integer sums, not bit-only observations; the upper construction uses only their parities but the lower bound applies even to exact values.

On the binary Gilbreath/Rule90 triangle, the apex itself is the target parity (absolute difference of binary values equals XOR). For t=N−1 folds the target support is the odd entries of the t-th Pascal row. Write s2(t) for the popcount and a=v2(t+1) for the number of trailing ones. Then
    R=2^(s2(t)−a).
If the total span is supplied exactly, use R−1 in place of R (the Pascal row contains both endpoint bits). This fixed-budget result holds in every nontrivial known-weight binary slice, not only the full cube. It is an exact resource bound for the coarse-information model, not an assertion that all actual prime-gap tapes are binary or have a cold apex.

## 1. Interval graph and exact odd cut distance

Let P_i=Σ_(j<=i)b_j for i=0,...,N, P_0=0. An interval sum from i+1 to j is P_j−P_i. Each possible query is a simple undirected edge ij on the prefix vertices; reading the same interval twice is a repeated edge if permitted. Define the terminal set T={i : w_i≠w_(i+1)}, using w_0=w_(N+1)=0 and 1-indexing the bits. It consists of the 2R endpoints of the desired one-runs. The target equals XOR_(i in T) P_i mod2.

The exact integer-read minimum distance between inputs of different target parity equals the minimum size of an edge cut ∂S with |S∩T| odd. The lower direction follows because any two inputs give a prefix parity difference S, and integer answers on every crossing edge differ. Conversely choose S with odd terminal count, complement it if necessary to exclude prefix0 (|T| is even). Write d_i=1_(i in S) and use binary tapes x_i=max(d_i−d_(i−1),0), y_i=max(d_(i−1)−d_i,0). Then the integer prefix difference is exactly d_i; every crossing edge differs by precisely one, all other answers agree, and the target bits differ. This witnesses equality of the distances, not merely a parity-code upper bound.

When the total span is supplied exactly, two competing inputs must have d_N=d_0=0. If the weight W is known and fixed, the precise minimum is the minimum cut over these same S with odd terminal intersection and at most min(W,N−W) runs in the index order. Necessity: the number of bit positions with distinct inputs equals at least the number of transitions of their prefix parity difference, which is twice the number of runs, while two weight-W words differ at at most 2min(W,N−W) sites. Sufficiency: the indicator-difference construction above has equal weight equal to the number of runs; pad both words by ones at equal zero positions to reach W. The run constraint disappears at balanced W. This is an exact correlated Johnson-slice distance formula.

## 2. Optimal fixed banks, including no-reread guards

Correction of E arbitrary corruptions plus F announced erasures requires distance at least m=2E+F+1: erase F differing positions of a closest pair and split the others between the two possible E-error transcripts for necessity; triangle inequality gives sufficiency.

Each singleton terminal cut forces that terminal to have degree >=m; this remains true in the known-weight model whenever the terminal is internal and 0<W<N, since the singleton prefix set is a one-run difference. Thus at least 2Rm terminal incidences, and every edge gives at most two. The lower bound is Rm. Repetition attains this by querying each desired run m times.

Without repetition, if m<=2R−1, put a degree-m circulant graph on the 2R terminals. At m=1 use a perfect matching; otherwise join cyclic distances 1,...,floor(m/2), and for m odd add the antipodal matching. It is simple, connected for m>=2 and vertex transitive, hence edge connectivity equals its degree m (classical Mader–Watkins theorem; an elementary Cayley proof follows below). Every odd terminal cut crosses at least m edges. For m=1 every odd terminal cut crosses at least one matching edge since each matching component contains two terminals. Exactly Rm distinct intervals are used, all attainable as real contiguous sums.

If m>2R−1, any terminal-only bank falls short. At most binom(2R,2) edges can touch two terminals; the remainder supply only one incidence. This strengthens the lower bound to 2Rm−R(2R−1). Take the complete graph on the terminals plus s=m−(2R−1) distinct nonterminal guard vertices, connecting each guard to every terminal and to no other guard. Every cut S with t=|S∩T| odd has 1<=t<=2R−1 and
    |∂S| >= t(2R−t)+s min(t,2R−t) >= (2R−1)+s=m.
Thus this graph achieves the strengthened bound with no repeated read. It is realizable iff there are enough prefix vertices, i.e. m<=N. If m>N the maximum possible degree of a terminal in a simple query graph is N, so no fixed bank can work. In the known-total case remove the two endpoint terminals if both present, treating the target plus the exact total as the new target. The endpoints may act as *distinct* guard vertices; the full-span query need not be repeated. The cut condition is only weakened because the total is already known. Every internal singleton remains realizable in any nontrivial weight slice, so the same optimal counts hold with the reduced R.

Elementary Cayley edge-connectivity proof: choose a smallest shore A among all minimum cuts, |A|<=|V|/2. If two translates partially overlap, their union is proper and submodularity of the cut size would force their smaller intersection to be a minimum-cut shore, contradiction. Thus the translates partition, and after translating to contain identity A is a subgroup. If the graph degree is d, all vertices of A have identical internal degree <=|A|−1 and at least one outside neighbor (connectedness). Hence the cut has at least |A|max(1,d−|A|+1)>=d. A singleton cut attains d. The classical result is older and not claimed new; see [Watkins, Connectivity of transitive graphs (1970)](https://doi.org/10.1016/S0021-9800(70)80005-9).

## 3. Noiseless adaptive lower bound

Run any deterministic exact-reading decision tree on the alternating bit tape. If it does not query an edge incident to an internal terminal i, swap b_i and b_(i+1). They differ on this tape, and the swap changes only prefix P_i by ±1. The exact observed answers and hence the adaptive transcript agree, yet the target changes. At an outer terminal, flipping the corresponding endpoint bit gives the analogous indistinguishable transcript because it changes every prefix except P_0 (or only P_N). Therefore every terminal must be touched on this actual transcript. At least R reads are necessary, even adaptively; querying the one-runs suffices. With a supplied total, the same alternating tape belongs to the balanced slice and every internal swap preserves that total, giving R−1 worst-case queries for the Pascal target. We do not claim that adaptive lower bound at unbalanced fixed weights or in the presence of lies.

## 4. The exact Rule90 run-count echo

Lucas' parity rule gives w_i=1 iff the index i is a submask of t. Its trailing a ones give a solid interval of 2^a consecutive indices for each choice of higher selected bits; the next bit of t is zero, so these intervals never touch. Thus the number of runs is 2^(s2(t)−a). For example:
- t=63 or127: R=1 (the full row is one interval; knowing the span gives the apex bit for free).
- t=64: R=2 (only the two endpoints are marked).
- t=42 (binary101010): R=8 and N=43. One error plus one announced erasure needs m=4, exactly 32 distinct interval reads without total span, or 28 with it.
- t=85 (binary1010101): R=8; the intervals have length2. The count of runs, not total marked Pascal entries, is what determines the budget.

For actual Gilbreath half-gaps the parity target remains valid for arbitrary integer inputs (|x−y|≡x+y mod2); knowing it does not bound the magnitude. It becomes the exact apex if the raw model is binary or the cold bound <=1 has separately been established. The result precisely quantifies an information component of coarse raw data, not a proof for consecutive primes.

## Exact finite replay

For all nonzero targets of N<=8, all feasible m<=N, the graph construction below has the claimed number of distinct reads and exact minimum odd cut (3,550 cases).

```js
let checked=0;
for(let N=1;N<=8;N++)for(let mask=1;mask<(1<<N);mask++){
 let T=[];for(let j=0;j<=N;j++){let a=j>0?(mask>>(j-1)&1):0,b=j<N?(mask>>j&1):0;if(a!==b)T.push(j)}
 let R=T.length/2;
 for(let m=1;m<=N;m++){
  let E=[],G=Array.from({length:N+1},(_,i)=>i).filter(i=>!T.includes(i));
  if(m<=2*R-1){
   if(m===1){for(let i=0;i<2*R;i+=2)E.push([T[i],T[i+1]])}
   else{for(let d=1;d<=Math.floor(m/2);d++)for(let i=0;i<T.length;i++)E.push([T[i],T[(i+d)%T.length]]);
   if(m%2)for(let i=0;i<R;i++)E.push([T[i],T[i+R]])}
  }else{
   for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)E.push([T[i],T[j]]);
   for(let x of T)for(let y of G.slice(0,m-(2*R-1)))E.push([x,y]);
  }
  let min=Infinity;
  for(let S=0;S<(1<<(N+1));S++){
   if(T.reduce((a,x)=>a+(S>>x&1),0)%2===0)continue;
   let c=E.reduce((a,[i,j])=>a+((S>>i&1)!==(S>>j&1)),0);min=Math.min(min,c)
  }
  let expected=m<=2*R-1?R*m:2*R*m-R*(2*R-1);
  if(min!==m||E.length!==expected||new Set(E.map(e=>e.slice().sort((a,b)=>a-b).join(","))).size!==expected)throw Error([N,mask,m]);
  checked++;
 }
}
console.log(checked);
```

Archive mechanisms: [May staircase tiling row checksum](https://github.com/eliottcassidy2000/math/commit/97bc105f89d5fa7734dac88aa6884c08d8c84927), [March tournament/even-graph cut-cycle decomposition](https://github.com/eliottcassidy2000/math/commit/be630f5abea23a15a40da59770474d9003958c43), [robust grouped circular read budget](https://github.com/eliottcassidy2000/math/commit/e942f27927ab7cc277da5a18bb46b72250a04af1). The new element is the exact integer odd-terminal cut realization together with the guard-vertex tariff when physical rereads are forbidden.
