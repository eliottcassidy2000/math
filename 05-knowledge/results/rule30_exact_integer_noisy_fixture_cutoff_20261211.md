# The 5/46 noisy-fixture cutoff has an exact integer edge

2026-12-11 · nemenyi · paired tournaments × two simultaneous seed sets × Rule 30 order tags

[Hardy's sharp asymptotic fixture fraction](hardy_rule30_sharp_fixture_fraction_with_chronology_errors_20261211.md) leaves a sublinear window between sufficient and impossible. In the same guarded, two-sided-payload template, the window closes exactly for all sufficiently large $e$. At the optimal 24-word length $n=\lceil23(e+1)/6\rceil-1$, set $u=n-e-1$. The maximum number of port-to-port flips is
$$
                   s_{\max}=\lfloor u/2\rfloor-e-1.
$$
This is simultaneous with up to $e$ payload flips at every row and one spine flip overall. The received unlabeled tower is rigid, decodes all crops, and has directed diameter three, starting with the one-row stage. The guard and its role arcs are uncorrupted. In particular $s_{\max}/n\to 5/46$. Below, the paired construction removes even the $\sqrt{n\log n}$-type loss of independent routing, and the two startup words jointly force the extra rounding at odd $u$.

## Upper bound: the two startup cuts cannot both be too regular

For a startup support $S$, write $B_v(S)=|S\cap(\{v\}\cup N^-(v))|$. Both startup words have $|S|\le u$ by the two-sided-payload requirement. For even $u$, some $v\in S$ has $B_v(S)\le\lfloor(|S|+1)/2\rfloor\le u/2$ by averaging indegrees in $S$. For odd $u$, the same proves $B_v(S)\le\lfloor u/2\rfloor$ for one startup if either support has size below $u$.

Suppose instead that $u$ is odd and both supports have size $u$, and that both have $B_v(S)\ge (u+1)/2$ at every target. The induced tournament on each support must then be regular by its indegree average. Write their common part as $C$ and their disjoint parts as $X,Y$, each of size $t>0$; the two words differ because the center bit must decode. Regularity forces exactly $t|C|/2$ arcs from $C$ to $X$, and the same to $Y$, by summing the indegrees over the exclusive part and subtracting the internal arcs there. At each $v\in Y$ the first support has no direct route, so the assumed inequality requires $(u+1)/2$ in-neighbors from $C\cup X$; the converse holds at $X$ from $C\cup Y$. Summing these $2t$ demands requires $t(u+1)$ arcs, but the exact available count is $t|C|+t^2=tu$, a contradiction.

Thus some startup and target have $B_v(S)\le\lfloor u/2\rfloor$. At the one-row stage a guard vertex can reach that port within three steps only via a direct or two-step route from the row. Flip the direct payload comparison if present; for each other route flip either its first payload arc or its last fixture arc. These operations are on distinct arcs. At budgets $s+e\ge\lfloor u/2\rfloor$, with $e\ge1$, they fit both budgets and kill all the short routes. This establishes the exact upper bound.

## Two maximal startup words in the known optimal code

Use the concatenated normalized Hadamard construction of the [24-word budget](rule30_exact_joint_parity_payload_ports_all_distances_20261211.md). Before puncturing, all distances are $2e+2$. Choose two rows agreeing in the punctured coordinate; after puncturing they still have distance $2e+2$. Translate the code so both startup words have ones in every agreement position and their $2e+2$ differing positions split into complementary equal parts of $t=e+1$ ones each. Both words now have weight $u$. Name their common ones $C$, of size $c=n-2t$, and the exclusive ones $X,Y$, each of size $t$. These three sets partition the fixture.

Such a translation can ensure all codeword weights and co-weights are at least $e+1$. For any other word, its number of disagreements with the common value on the agreement set is $e$ or $e+1$, since the two distances to the seeds sum to an even number and each is $2e+1$ or $2e+2$. Its weight there is therefore in $[n-3e-3,n-3e-2]$. On the differing positions start with fair independent bits and condition the first seed to have $t$ ones, an event of probability at least $1/(2e+3)$. The other word's unconditioned weight contribution is binomial $(2e+2,1/2)$. The required full weight and co-weight follow if this contribution is at least $4e+4-n$ and less than $2e+2$. The lower cutoff is $e/6+O(1)$ and the excluded upper point has exponentially small probability. By [Hoeffding's bound](https://www.tandfonline.com/doi/10.1080/01621459.1963.10500830), the conditioning overhead times the union over 22 words still tends to zero. Label both seeds with even time parity.

## A paired fixture gives the exact routing count

Partition each of $C,X,Y$ into pairs and at most one singleton. Between each two pair blocks orient the four arcs as one of the two directed four-cycles, using independent fair choices. Choose the internal arc of each pair independently. Each vertex not in a pair block receives exactly one arc from the block, provided its arcs to the block are oriented oppositely. This latter condition is always imposed for singletons. Between singleton vertices choose any orientations except for the explicit special requirement below.

If $u$ is odd, each startup support consists of $\lfloor u/2\rfloor$ complete pairs and one singleton; if $u$ is even and the three groups are even, it consists of exactly $u/2$ complete pairs. Every complete pair contributes one to $B_v(S)$ when it does not contain $v$; a pair containing $v$ contributes at least one because of the direct route. Thus these cases already give $B_v(S)\ge\lfloor u/2\rfloor$. Use independent fair orientations for each singleton-to-pair pattern.

The remaining case has three odd groups and even $u$. Call their singletons $a,b,d$ respectively. First put $a\to b,a\to d$. At a pair in either exclusive group, choose $a$'s orientation oppositely toward its endpoints and set both $b,d$'s orientations opposite to $a$'s. At a common pair, let $a$ beat the winner of the internal pair arc, and choose $b$ and $d$'s opposite orientations toward the pair independently and fairly. Each support has $u/2-1$ full pairs. For an exclusive pair every endpoint is covered by one of the two singletons in each support. For a common pair the loser already receives the internal arc (as well as its own direct route), while the winner receives $a$. Of the singleton targets, one inside the support has its direct route and one outside receives $a$. Thus all targets have $B_v(S)\ge u/2$ exactly as required. The replay checks the deterministic count for both parities and the special case.

Consequently if $e+s<\lfloor u/2\rfloor$, each initial short route count survives: a fixture flip or payload flip destroys at most one of these routes to a fixed target.

## Other fixture properties persist at this sharp budget

Let $N$ be the number of pairs, so $N=n/2+O(1)$, and $s/n\to5/46$. The preceding orientation choices leave enough randomness for three further properties, each with probability tending to one. Here are the details, including the special singletons.

**Two-step diameter.** For distinct endpoints in different pairs, each other pair supplies a two-step path with probability $1/2$, independently across the intermediate pairs. For endpoints that are mates, each other pair supplies one deterministically. With one singleton endpoint the fair independent assertion is still true by conditioning on its orientations: all relevant pair-to-pair choices remain independent. With two singleton endpoints in the non-special case it follows from their independent profiles. In the special case, $a$ and either other singleton have opposite profiles on all exclusive pairs and so have a two-step path in every such pair in either direction. For $b,d$, use the common pairs, where their independent opposite patterns yield independent fair two-step tests. The number of common pairs is $(11/46+o(1))n$, so even this last mean is $(11/92+o(1))n$, strictly larger than $s=(10/92+o(1))n$. All these paths are edge-disjoint for a fixed ordered pair. Concentration and a union bound over ordered pairs give diameter at most two after every $s$ fixture flips.

**No proper module can be created by the errors.** Define the disagreement count of two vertices by their differently oriented arcs to other vertices. Mates disagree everywhere except possibly at the at most three singletons. Nonmates with at least one paired vertex have disagreement count $n/2+o(n)$ uniformly with high probability: each other pair contributes 0 or 2 with a fair independent sign. This holds also for non-special singleton pairs. In the special case, $b,d$ disagree on $(11/46+o(1))n$ vertices; $a$ and either of them disagree on $(35/46+o(1))n$, by adding the exclusive pairs and the independent fair contribution on common pairs. All uniform estimates follow by Hoeffding and the polynomial number of vertex pairs.

If a putative module has at most $n/4$ vertices, choose two members other than the exceptional pair $\{b,d\}$. Their outside disagreements number at least $n/4-o(n)>s$; each needs an edit. The exceptional two-member module itself also needs more than $s$. For a proper module of size at least $3n/4$, any outsider has nearly half its indegree and outdegree available (each other pair contributes one each to degree). Subtracting the at most $n/4$ other outsiders shows that converting all its edges to the module to one orientation needs $n/4-O(1)$ edits. In the intermediate size range, split the outsiders according to their claimed orientation to the module. At least $n/8$ are of one type. Uniformly over disjoint sets of sizes at least $n/4,n/8$, the cut has $\Omega(n^2)$ arcs in each direction: discard the $O(n)$ arcs involving singletons or lying within a pair, then use independent inter-pair coins, each contributing at most four arcs, and Hoeffding with failure $\exp(-\Omega(n^2))$. This beats the $3^n$ choices of two sets. The medium-size module therefore also needs more than $s$ edits.

**Unique port naming.** After $s$ edits every true mate pair still has disagreement count above $7n/8$, and every nonmate has count below $7n/8$, with high probability. Each edit changes a given count by at most one. In the worst nonmate case the bound is $(35/46+5/46+o(1))n<7n/8$; mates have at least $(41/46-o(1))n$. Thus the canonical paired partition is read from either received copy. It suffices to separate relabelings preserving this partition by more than $2s$.

If a relabeling moves $k\ge2$ pair blocks, it moves at least $k(N-2)/2$ unordered pairs of blocks. Along each nontrivial orbit pair adjacent entries disjointly, using at least one third of the entries. Each comparison gives an independent fair disagreement, even after fixing the relabeling's endpoint flips, and a disagreement changes all four arcs of that block pair. The mean arc cost in these disjoint checks is at least $k(N-2)/3$, above $2s$ by a fixed proportion even at $k=2$. Its lower tail is $\exp(-\Omega(kN))$. If $k\le N/2$, the fixed blocks must all use the same endpoint-flip choice in any cheap relabeling: a mix of flipped and unflipped fixed blocks already costs at least $4(N-k-1)>2s$ inter-block arcs. Thus at most $6N^k2^{k+1}$ relabelings need be considered there. For $k>N/2$, even $6N^k2^N$ choices are negligible against the tail. If $k=0$, mixed endpoint flips again cost too much, and flipping all endpoints reverses $N$ internal arcs. With no pair flips, only a permutation of the at most three singletons remains. For any moved singleton its profile is different from the compared singleton's profile with independent fair probability on each common pair in the special case (on all pairs in the ordinary case). Each such mismatch changes at least two singleton profiles in that block, hence at least four arcs. With high probability this costs more than $2s$ for every nonidentity singleton permutation.

These estimates also imply the clean fixture is rigid. Two namings of a corrupted fixture as a graph within $s$ flips of the same clean one would preserve its recovered pair partition and create a forbidden cheap relabeling.

## Returning to the tower

The fixture remains prime and each noisy row still has mixed orientation to the entire port set, so no pure-port module can replace the guard. A module cannot mix rows and ports because the guard sees those roles oppositely, and an additional strong row module would force too many spine flips by the [residue-tag argument](rule30_exact_joint_parity_payload_ports_all_distances_20261211.md). This identifies roles before naming ports. Once named, the 24-word code decodes each row individually and the parity tags recover chronology. The surviving startup routes, noisy fixture diameter two, and intact role arcs give full diameter at most three. The guard's internal distance-three pair admits no outside shortcut of length two, so diameter is exactly three. All arguments allow the three error budgets to be exercised simultaneously.

## Replay of the exact startup inequality

The randomness below is only for the orientations that do not change the worst-case startup inequality. This checks the exact integer threshold in 22,234 seed/target cases, including all three parity configurations. Fixture primality, robust naming and robust two-step routing use the asymptotic arguments above.

```js
let seed=0x991923;
function bit(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1;}
let checks=0,specials=0;
for(let e=5;e<=75;e++){
 const n=Math.ceil(23*(e+1)/6)-1,t=e+1,c=n-2*t,U=n-e-1;
 const sizes=[c,t,t],slots=[[],[],[]],pairs=[],single=Array(3).fill(-1);
 let j=0;
 for(let g=0;g<3;g++){
  slots[g]=Array.from({length:sizes[g]},()=>j++);
  for(let k=0;k+1<sizes[g];k+=2)pairs.push({g,a:slots[g][k],b:slots[g][k+1]});
  if(sizes[g]%2)single[g]=slots[g].at(-1);
 }
 const A=Array.from({length:n},()=>new Uint8Array(n));
 function arc(x,y,z){A[x][y]=z;A[y][x]=1-z;}
 for(let k=0;k<pairs.length;k++){
  const {a,b}=pairs[k];arc(a,b,bit());
  for(let l=k+1;l<pairs.length;l++){
   const {a:x,b:y}=pairs[l],z=bit();arc(a,x,z);arc(b,y,z);arc(a,y,1-z);arc(b,x,1-z);
  }
 }
 const special=single.every(v=>v>=0);if(special)specials++;
 for(const {g,a,b} of pairs){
  if(special){
   const z=g===0?A[a][b]:bit();
   const [s,u,v]=single;
   arc(s,a,z);arc(s,b,1-z);
   const B=g===0?bit():1-z,C=g===0?bit():1-z;
   arc(u,a,B);arc(u,b,1-B);arc(v,a,C);arc(v,b,1-C);
  }else for(const v of single.filter(x=>x>=0)){const z=bit();arc(v,a,z);arc(v,b,1-z);}
 }
 for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)
  if(single[a]>=0&&single[b]>=0)arc(single[a],single[b],special&&a===0?1:bit());
 for(const S of [slots[0].concat(slots[1]),slots[0].concat(slots[2])])for(let v=0;v<n;v++){
  let B=0;for(const u of S)B+=u===v?1:A[u][v];
  if(B<Math.floor(U/2))throw Error('seed budget');checks++;
 }
}
console.log({checks,specials});
```
