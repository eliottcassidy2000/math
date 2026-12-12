# Gilbreath on a compensated growing sieve, robust to adaptive deletion

**Theorem (random model, not the primes).** Put odd candidate 2x+1 at integer coordinate x≥1. For some absolute η>0, exclude candidates divisible by any odd prime up to y(x)=(log(10+x))^η. Independently retain each eligible x with probability min(1/2, 1/[log(10+x)·V(y(x))]), where V(z)=∏_(3≤p≤z)(1−1/p). Thus the thinning compensates for the sieve density. Let n be the number of successive gaps in any subsequence starting at the first random survivor. Write L=log log n and L₂=log L. There is c>0 such that almost surely, for every sufficiently large n, every such subsequence obtained by skipping at most cn/(L L₂) random survivors has binary left apex, **provided its own largest gap is at most cn/(L L₂)**. The deletion may be selected after inspecting the entire realization. In particular, the hypothesis on the gap is automatic for sufficiently small absolute c if one also caps each consecutive run of omissions at O(n/[(log n)^2 L L₂]). With no deletions the largest gap is O((log n)^2), almost surely, and the binary apex conclusion is unconditional in the model.

This develops [Euler’s growing-wheel theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797061672264759) and [Cauchy’s sparse-pair variant](https://github.com/eliottcassidy2000/math/commit/5c7e8aad15c9b7604e1f8aa250410fb609b6a1dd): the sieve cutoff is a fixed power of log x, not order log log x. No interval of observation is required to contain a full wheel period. The residue-dependent gaps are not independent. [Shannon’s parallel beta-sieve improvement](https://github.com/eliottcassidy2000/math/commit/af9d4d7c2b2ab39c92adf64c10e2a1c655952d5d) permits a larger cutoff exponent without adversarial deletion; our additional conclusions are the sharp exposure scale in the short window regime, adaptive-deletion tolerance, and uniform linear next-gap capacity. The argument tolerates adaptive removal of sites, not just predetermined edits to a gap word.

## 1. Local exposure, no full wheel period

Use dimension-one and dimension-two versions of the [fundamental lemma of sieve theory](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) in any integer interval of length H comparable to log x near x. For a fixed cutoff z comparable to (log x)^η, the single admissibility count is asymptotic up to absolute constants to H/log z, and the count of starts of adjacent admissible positions is comparable to H/(log z)^2. Indeed the forbidden residue classes for 2u+1 and (2u+1)(2u+3) are exactly one and two, respectively, at each odd prime. Squarefree moduli d have progression counting error at most 2^ω(d). Take sieve level T=H^(1/4); the total remainder is O(T log T), negligible even for the paired count, and log T/log z is sufficiently large by the choice of η. The single and paired prime products have the stated orders by Mertens and the convergent quotient of ∏(1−2/p) by ∏(1−1/p)^2. Variable cutoff sandwiches each count between fixed cutoffs at the two ends of the interval. The same comparisons hold uniformly across [x/2,2x]. Adjacent pairs can be chosen disjoint by retaining at least half their edges.

Write ε(x) for the smallest loss of probability when the next retained landing distance, looking in either direction from a fixed current site x, is required to lie in a 2-separated set. For the lower bound, in the first H positions at most O(H/log z) sites are eligible; survival to each of them has probability at least a constant because the rate is O(log z/log x). Each disjoint adjacent pair therefore places mass ≫log z/log x on a point that a 2-separated set must miss. It follows that ε(x)≫1/log z. For sharpness, take an independent subset of the adjacency graph of eligible positions containing every isolated vertex. Only nonisolated positions can be lost. Each H-block contains O(H/(log z)^2) such positions (extend the count at most two sites past its endpoints). Its landing probability per point is O(log z/log x) times the survival to its start. Single-site lower bounds make that survival decay geometrically by blocks throughout distance x/2, and the probability of going farther is exponentially small in x/H. Thus ε(x)≪1/log z as well. Backward space exhaustion cannot affect this asymptotic. In particular, uniformly for sqrt(n)/2≤x≤2n^3 we have a loss ≥c₀/L. The paired sieve is essential to this scale: prime-like average density alone does not yield the adjacent-pair lower bound.

A deterministic window of length C(log n)^2 in [1,n^3] contains Ω(C(log n)^2/L) sites surviving even the largest cutoff there, by the single-site lower bound applied to this larger window. Each such site has retention probability ≫L/log n (including the finite small coordinates, after decreasing the constant). The chance it has no retained sites is at most n^(−c₁C). A union bound proves, with summable failure, that the first n+k+1 random survivors occur before n^3 for k=o(n), and that all their original gaps are O((log n)^2). The same argument controls the finite initial interval.

## 2. The deletion does not use up the last fresh bit

Use the towers and separation lemma of [Chase–Hunter–Tao §§3–4](https://arxiv.org/html/2607.08712v1). A bad apex for a word of n nonnegative gaps bounded by D implies an attained tower. There are at most 2^D(en/D+e)^(2D) tower shapes, by the counting in their Proposition 4.1. One of its left/right shadows has at least n/2 indices. In the corresponding exposure order each of these indices is constrained to a 2-separated set of possible gaps, determined by the gaps already exposed. This is a metric fact: changing the endpoint gap by one changes every successive absolute-value fold by one in magnitude. Only the count and shadows of towers are used, not the independent-gap hypothesis in that proposition.

For a fixed omission vector (j₁,…,jₙ), with sum≤k, reveal jᵢ successive intermediate random survivors first, then reveal one further survivor to end the new gap. The intervening length is now known. Translating a 2-separated constraint by that known length leaves it 2-separated. The conditional moving-wheel estimate therefore still applies to the **last** landing. The earlier landings need incur no charge at all. This is the reason selection of deletion sites need not be independent of the original sample: the final union is over all omission vectors, of which there are exactly binom(n+k,k), rather than a probability assumption on the selection procedure.

Discard the first ceil(sqrt(n))+2 gap indices from the chosen shadow. At every remaining constrained exposure, on a successful trajectory inside [1,n³], the current site is ≥sqrt(n)/2 because every original gap has length at least 1. If an exposure is not inside the permitted coordinate window, kill the trajectory rather than conditioning on future survival. In backward exposure, fix the last survivor coordinate first and condition only on retention of that site; unexplored sites to its left are still independent. Union over the ≤n³ possible last coordinates, without conditioning on its rank in the sequence. Forward exposure at the first survivor leaves the unexamined sites fresh. Iterating the conditional bound in either direction gives, up to the summable localization error, the uniform bound

    (1+n³) binom(n+k,k) 2^D (en/D+e)^(2D)
      · exp[−(c₀/L)(n/2−ceil(sqrt(n))−2)].

Both logarithmic counting costs are O(c n/L) if k,D≤cn/(L L₂), with absolute implied constants for sufficiently large n. Taking c sufficiently small gives a summable bound exp(−Ω(n/L)). Borel–Cantelli proves the theorem. If the original maximum is at most C(log n)^2, a run of r skipped sites merges at most r+1 gaps, giving the stated automatic sufficient cap. Subtracting 1 from every half-gap has no effect at positive depth, so either standard normalization gives the same apex conclusion.

The discrete dictionary is an ordered residue graph plus a marked product of scalar comparison gates. A deletion replaces an interval of that graph by one edge; the relevant mark is the last transition, not a new independent draw for the entire merged edge. At a tower shadow this is the bit the unweighted comparison tournament does not retain. For actual primes no unexposed Bernoulli draw is available and no coupling at this deletion scale has been proved. The theorem does not establish integer Gilbreath, or an absolute shtuka.

## 3. With no adversarial deletions, all sufficiently late prefixes have a linear next-gap budget

Almost surely, for every sufficiently large n the first n original gaps enter the binary alphabet in a single row of depth
       
    d = O((log n)^2 log log n log log log n).

Their right edge then certifies **every** normalized next gap up to c₂n, not just the next random draw. The two claims use different exposure penalties on the same marked comparison board.

For binary entry, use the tower bound on all windows of m=d+1 adjacent gaps among the first n. On the localization event take D=C(log n)^2 and m=ceil(A D L log(2+L)). For each chosen exposure direction fix its starting coordinate, and union over at most n³ coordinates. Discard at most a fixed number of shadow indices at bounded coordinates; the local lower bound c₀/L is uniform at every other coordinate inside the polynomial window. For a single start and direction, the logarithm of the tower bound is O(D log(2+L))−(c₀/L)(m/2−O(1)), which is at most −c₃D log(2+L) for sufficiently large fixed A. This beats the polynomial union and is summable. Thus every apex of that local depth is binary, which is precisely the whole row certificate.

For the budget, alongside the two-site test use the one-site sieve **separately in each parity class of coordinates**. This adds no odd-prime exclusion since the modulus 2 is coprime to every odd sieve prime. Each parity has ≫H/log z eligible points among the first H possible landing sites, and each such point contributes ≫log z/log x. Consequently the next gap has each parity with probability at least an absolute δ>0, uniformly in the exposure range. Starting from a fixed retained endpoint, reveal the last half of the gaps backwards. The right diagonal's parity at depth t is the reverse Pascal transform of the first t+1 revealed gaps, with coefficient 1 on the newest gap. Given previous draws the probability that this diagonal bit is 1 is therefore ≥δ. The elementary conditional Chernoff bound gives Ω(n) such ones at depths d through floor(n/2), except with probability exp(−Ω(n)); kill trajectories that leave the exposure window and union over endpoints. This is summable and these ones are actual integer ones because of the binary-entry certificate.

If the resulting binary suffix of the right edge has S ones, then any extra gap up to 1+S remains at most 1+S through the earlier folds, whose references are bounded by D≪S. The final suffix spends one on every input still above 1, per mark of size 1, and zeros do nothing. Thus the new apex is binary for all those extra gaps. This proves eventual linear lower capacity in this model without requiring a prefix-by-prefix experimental check, and differs from just bounding the biggest safe point in a possibly gapped safe set. Neither part substitutes for the corresponding prime-specific estimates.

## Exact replay

Full periods for six finite wheels (271,548 coordinates) check both residue counts. Two independent enumerations of the forward and reverse last-landing laws, with deterministic holes and five omission plans, agree on 4,758 nonzero exact dyadic masses. This replay is a control on the local counting and scanning, not evidence about deterministic prime deletions.

```js

const mod=(x,p)=>(x%p+p)%p;
let W=1,count=0,carry=1,adj=1;
const primes=[];
for(const p of [3,5,7,11,13,17]){
  primes.push(p);W*=p;carry*=p-1;adj*=p-2;
  const ok=x=>primes.every(p=>mod(2*x+1,p)!==0);
  let U=0,A=0;
  for(let x=0;x<W;x++){U+=+ok(x);A+=+(ok(x)&&ok(x+1));}
  if(U!==carry||A!==adj)throw Error("CRT");
  count+=W;
}
function go(g){g=g.slice();while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(g[i]-v));return g[0];}
let exact=0,fails=0;
for(const holes of [[],[3],[2,5,8],[1,4,5,10]])for(const dir of [1,-1]){
 const S=Array.from({length:12},(_,j)=>j+1).filter(x=>!holes.includes(x)).sort((a,b)=>dir*(a-b));
 const n=S.length, start=dir===1?0:13;
 for(const omit of [[0,0,0,0],[1,0,0,0],[0,1,1,0],[2,0,1,1],[0,0,0,3]]){
   let brute=new Map(),gen=new Map();
   const emit=(M,g,w)=>{const k=g.join(",");M.set(k,(M.get(k)||0)+w);};
   for(let mask=0;mask<2**n;mask++){
     const arr=[start,...S.filter((_,i)=>(mask>>i)&1)]; let a=0,g=[];
     for(const k of omit){const b=a+k+1;if(b>=arr.length)break;g.push(Math.abs(arr[b]-arr[a]));a=b;}
     if(g.length===omit.length){emit(brute,g,2**(-n));fails+=+(go(g)>1);}
   }
   function scan(j,old,skipped,g,w){
     if(g.length===omit.length){emit(gen,g,w);return;}
     for(let h=j;h<n;h++){
       let q=w*2**(-(h-j+1));
       if(skipped===omit[g.length])scan(h+1,S[h],0,[...g,Math.abs(S[h]-old)],q);
       else scan(h+1,old,skipped+1,g,q);
     }
   }
   scan(0,start,0,[],1);
   if(brute.size!==gen.size)throw Error("size");
   for(const [k,w] of brute){if(gen.get(k)!==w)throw Error("mass");exact++;}
 }
}
console.log({count,exact,fails});
```
