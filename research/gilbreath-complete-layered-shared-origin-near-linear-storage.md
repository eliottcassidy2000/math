# Complete layered Pascal branching with nearly linear shared storage

**Synthetic admissible tapes, not consecutive primes.** The [two-block diamonds](https://github.com/eliottcassidy2000/math/blob/7fae4d2c17d452a83af037dd5496ab5e7b52e87a/research/ramanujan-gilbreath-shared-origin-recombining-diamonds.md) retain a single endpoint after each pair. Instead retain a short arithmetic progression of endpoints at **every** layer and allow **every** old endpoint to connect to **every** new endpoint. When the two progressions have the same spacing, the physical addresses they generate collapse to a one-dimensional interval of coefficient labels, even though choices come in pairs.

Fix a dyadic width b≥8, a compatible fixed C,K with rad(K)|C, a valid alternating/full beginning as in the [prescribed schedule extension](https://github.com/eliottcassidy2000/math/blob/e294f430ba457810a8a1a991fecf077ca5259156/research/gilbreath-infinite-extension-any-prescribed-full-alternating-schedule.md), a whole mask schedule, and a target L strictly above its minimal normalized limit. After a finite common beginning, we can achieve the following choices simultaneously:

- With **m fixed** (any positive integer), every sufficiently late block admits m endpoint choices, independent of all other blocks. The union of physical addresses through level N has O(N) distinct addresses. In particular any prescribed constant exponential prefix-entropy rate is attainable with linear storage (the constant depends on m).
- Alternatively take m_j=floor(log j/(log log j)^3) for sufficiently large j. Every late layer has m_j independently selectable endpoint colors. Through N the common union has O(N m_N) physical addresses, and the logarithm of the number of length-N prefixes is N log m_N+O(N), in particular (1+o(1))N log log N.

All the tapes share one permanently omitted residue at every prime, and every tape has the same limit L of its marked gaps divided by 2^j. Each seam has its own depth-b strict first hit. The construction below only needs elementary CRT counting, not a sieve uniform in a growing dimension.

## 1. The compression identity

Let u_j be the number of marks in block j (b or b/2). Its filler advance is (b−u_j)C. The central endpoint after block j is x_j. The layer-j endpoints are
```
x_j+r δ_j,      0≤r<m_j.
```
With central marked gap E_j, put x_j=x_(j−1)+u_j E_j+(b−u_j)C. Given old color r and new color s, set the actual mark to
```
E_j + (s δ_j−r δ_(j−1))/u_j.
```
All endpoints and paths are then exactly as specified. At a physical position after q marks in the block, the additional offset relative to the unperturbed passage is
```
[(u_j−q) r δ_(j−1)+q s δ_j]/u_j.
```
When δ_(j−1)=δ_j=δ, its coefficient of δ/u_j is an integer in [0,u_j max(m_(j−1),m_j)], regardless of the number of pairs. Thus each of the b positions produces only O_b(m_j) different addresses. At any spacing change the trivial estimate is O_b(m_j²).

## 2. One shared wheel bank

Take layer sizes m_j nondecreasing in the tail. For each j choose δ_j divisible by 3Kb and by b times 3K times the product of all primes through
```
T_j=b max(m_(j−1)m_j, m_jm_(j+1)) + 2b.
```
Use exactly that product times 3Kb. It changes at most O(m_N) times through N, since T_j is monotone and depends only on the neighboring layer sizes, each of which has at most O(m_N) jumps. Consequently the cumulative union through N has size O_b(Nm_N+m_N³), which is O_b(Nm_N) in the rate ranges above. The common beginning contributes only O(N) and one transition. Also log δ_j=O_b,K(m_(j+1)² log(2m_(j+1))) by the elementary bound on the product of integers through T_j.

Use a deterministic increasing prime ceiling Z_j of size O_b(Nm_N+m_N³) at j, large enough to dominate every cumulative union bound. New primes are larger than the old union's cardinality, so each admits an old hole. Freeze one hole per prime forever. For the central mark E_j, use the arithmetic progression of step 3K corresponding to the prescribed mask, so all actual marks are in the same progression.

At a prime p≤b m_(j−1)m_j+2b, all perturbations vanish modulo p; only the baseline is seen. Baseline feasibility is the small-wheel rule of the prescribed-schedule construction: for p≤b+1 the preceding penultimate address x−C is already allowed as well as the endpoint x. Indeed an alternating predecessor ends with filler C; a full predecessor has its mark divisible by this p by admissibility, and if it is used to establish the x−C witness one carries the last alternating endpoint forward through stationary full blocks. A stationary full block or an alternating block with zero pair return uses only these two allowed addresses. Primes dividing 3K are handled by the mask progression and rad(K)|C. For p>b+1 in this frozen range the unperturbed passage forbids at most b residues and cannot exhaust p; each new endpoint slope is a positive integer at most b. At larger p shifting the old endpoints does matter; all r,s together still forbid at most b m_(j−1)m_j classes of the mark and this is smaller than p. Branches start from old allowed endpoints. Hence every prime admits a local choice and the number of exclusions at each prime is at most D_j=b m_(j−1)m_j+2b. For p dividing the progression step, all allowed marks are in the same already-safe class, so no sieve there is necessary.

For clarity, if there are s_j relevant primes and at most D_j forbidden classes each, inclusion-exclusion has error at most (D_j+1)^s_j in the progression-index coordinate. The density is at least (D_j+1)^(-s_j): if p≤D_j+1 some class survives; if p>D_j+1 at most D_j fail. Thus an interval of 2(D_j+1)^(2s_j) indices suffices. In the growing case the elementary estimate π(Z_j)=O(Z_j/log Z_j) gives s_j=O_b(j/(log log j)^3), and log(D_j+1)=O_b(log log j). So the log of the required search window is O_b,K(j/(log log j)^2). The bounded m case is smaller. A prime beyond Z_j cannot fill the current union by cardinality. This checks the entire common union, not the branches one by one with different holes.

## 3. Hit timing, target limit, and storage sharpness

For large j take H_j=exp(j/log log j). It is subexponential, H_(j+1)/H_j→1, and dominates the required search windows as well as every mark perturbation O_b(m_jδ_j+m_(j−1)δ_(j−1)). Use a central subinterval in [L·2^j−3H_j/2, L·2^j−H_j], far enough from its ends to retain all perturbations. This entire tube lies above twice the preceding tube for large j. Start late from a valid prefix whose normalized mark remains strictly below L by a fixed positive amount (take a prefix of a train with normalized limit <L). Then the first step into the tube also passes the first hit. All blocks thereafter pass the exact local rule of marked gaps more than doubling. Their common limit is L because H_j=o(2^j).

Every choice of one color at each layer yields a distinct tape: its complete marked gaps recover the cumulative endpoints, and with fixed filler and mask the endpoints also recover every mark. Multiplying m_j gives the claimed counts. The storage efficiency has a matching information upper bound in such tubes: all layer-j endpoints lie in disjoint macroscopic bands for large j. Indeed their central increments are u_j L2^j+o(2^j), uniformly bounded below by a positive multiple of 2^j, and endpoint perturbations are o(2^j). Thus if a family in such tubes stores U_N addresses, its endpoint counts sum to at most U_N up to a fixed beginning. A tape injects into its endpoint vector, so AM–GM bounds its prefix count by (U_N/(N−O(1)))^(N−O(1)) times a fixed constant. This gives O(N) log prefixes at linear storage and at most N log m_N+O(N) at O(Nm_N) storage. The constructions match those bounds in order, including the leading coefficient in the growing case. No assumption about prime occurrences or Gilbreath's prime wall is used.

## Exact finite replay of the address compression identity

```js
for(const b of [8,16,32,64])for(const alt of [false,true]){
 const u=alt?b/2:b,C=10,E=1000000,x=121211;
 for(const m of [2,5,11,37])for(const drift of [0,1]){
  const d0=120*b,d1=(1+drift)*d0;
  const U=Array.from({length:b},()=>new Set());
  for(let r=0;r<m;r++)for(let s=0;s<m;s++){
   const e=E+(s*d1-r*d0)/u;
   let a=x+r*d0,q=0,a0=x;
   for(let i=0;i<b;i++){
    const marked=!alt||i%2===0;
    a+=marked?e:C; a0+=marked?E:C; q+=Number(marked);
    if(a!==a0+((u-q)*r*d0+q*s*d1)/u)throw Error('site');
    U[i].add(a);
   }
   if(a!==x+u*E+(b-u)*C+s*d1)throw Error('endpoint');
  }
  if(drift===0&&U.some(S=>S.size>u*(m-1)+1))throw Error('compression');
 }
}
```
