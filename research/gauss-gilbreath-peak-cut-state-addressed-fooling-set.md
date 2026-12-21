# State-addressed sampling proves 2205 states are necessary at a peak Gilbreath wheel cut

[Euclid's copied-seam obstruction](https://github.com/eliottcassidy2000/math/blob/dc3e849d94cb8972e0067191180ccd946aef8d82/research/euclid-gilbreath-dyadic-copy-seam-width-with-fixed-wheel-marks.md) and [Riemann's first wheel fooling set](https://github.com/eliottcassidy2000/math/blob/71a91078d870fec759ee05a1594cf15837946a19/research/riemann-gilbreath-wheel2909-peak-cut-fooling-set.md) ask whether the main peak is mostly redundant. On the P=2909 wheel, for the forced raw endpoint window [967749,968517], the row-19 reduced graph has a 2359-state cut after 442 output letters. **Any exact layered NFA for this window language needs at least 2205 states at that cut.** This is the same absolute cut coordinate as Riemann's 437 after 967754, with a different outer window. More than 93% of the currently used states are needed here; no claim about the shorter window or lowering the cutoff follows automatically.

The trick is to sample by named cut state, not from the root. From each state, independently walk a path to the right and a reversed path to the left. This gives a legal pair through the named state even if that state has almost no mass in root-started random walks. Twice through all states gives 4718 sampled pairs (not necessarily distinct). Re-evaluate both halves as **whole-word** reachable sets by exact dynamic programming. Greedily keep a pair only if for each earlier pair at least one cross-splice has disjoint masks. Two kept pairs cannot share *any* state in another exact NFA, because sharing a state would accept both cross-splices. Candidate generation is heuristic, but the 2205 incompatibility certificate is exact. The found set certifies a lower bound, not a maximum.

In the original reduced NFA, exact path multiplicities on these state-addressed sampled pairs are 3417 cases with one path, 1094 with two, and 207 with more than two, up to 112. The counts include repetitions and describe the sampling procedure, not the distribution over words. In particular a globally bounded two-path Gram shortcut is invalid for this graph as presented. This result does not prove that the near-rigid seam is a literal copied block.

Like [Shannon's exact quotient coloring](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md), the check uses forbidden cross-splices, but the conflict here is on accepted word pairs and so lower-bounds *all* replacement graphs, not just old-state merges. Compare the [separate width-five actual wheel seam](gauss-gilbreath-exact-multivertex-tensor-cut.md) where replacing old states by a single new seam is exact. They are opposite behaviors in one fixture.

## Replay

Use setup, make, reduce, foldNFA, count, reverse, singleton from [the wheel-language source](gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md). Set z=setup(2909,halfGaps) with the same million-gap indexed parity fixture, then run benchmark(z,967749,968517). To check the certificate separately, keep the winning path-pair list and recompute the two support masks for each retained pair; acceptance and incompatibility are just the two explicit intersection predicates.

```js
function benchmark(z,l,h) {
while(z.E[l]!==z.L[l])l--;while(z.E[h]!==z.L[h])h++;
let G=reduce(make(z,l,h),1),B=null,max=0,T=0,K=0;
for(let t=0;t<170;t++){let width=count(G).width;if(width>max){B=G;T=t;max=width;K=G.findIndex(x=>x.length===width);}if(singleton(G))break;let H=foldNFA(G,20000);if(!H)break;G=reduce(H,1);}
let R=reverse(B),D=B.length-1,all=[],seed=104729;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
function word(X,i,j){let q=[];for(;i<D;i++){let e=X[i][j],o=e[rnd(e.length)];q.push(o[0]);j=o[1];}return q.reverse();}
function read(X,w){let curr=new Map([[0,1n]]);for(let i=0;i<w.length;i++){let next=new Map();for(let [j,c]of curr)for(let [v,k]of X[i][j])if(v===w[i])next.set(k,(next.get(k)||0n)+c);curr=next;}return curr;}
let stats={};for(let trials=0;trials<2;trials++)for(let i=0;i<max;i++){let p=word(R,D-K,i),q=word(B,K,i);let P=read(B,p),Q=read(R,q),A=0n,C=0n,ways=0n;for(let j of P.keys())A|=1n<<BigInt(j);for(let j of Q.keys())C|=1n<<BigInt(j);for(let [j,c]of P)ways+=c*(Q.get(j)||0n);if(!ways)throw Error("path");let label=ways<=2n?String(ways):"above2";stats[label]=(stats[label]||0)+1;all.push({A,C,p,q,ways});}
let win=[];for(let mode=0;mode<12;mode++){let chosen=[],pool=[...all];if(mode===0)pool.sort((x,y)=>Number(x.ways-y.ways));else for(let i=pool.length-1;i>0;i--){let j=rnd(i+1);[pool[i],pool[j]]=[pool[j],pool[i]]}for(let x of pool)if(chosen.every(y=>!(x.A&y.C)||!(y.A&x.C)))chosen.push(x);if(chosen.length>win.length)win=chosen;}
return {l,h,T,K,max,stats,fooling:win.length,maxWays:all.reduce((x,y)=>x>y.ways?x:y.ways,0n).toString()};}
console.log(benchmark(z,967749,968517));
```

## Same exact window as the 22-pair benchmark: 2215 states

Repeat with forced endpoints [967754,968226], structural quotient mode 2 and four samples at every cut state. At row 19 the first width-2359 cut is after 437 letters. The witness improves to **2215 pairwise incompatible word pairs**, proving that at least **93.89%** of the presented width is unavoidable at this cut, even if all cut vertices are rebuilt. This closes the comparison in the identical window, rather than just at the same absolute coordinate. Among 9436 addressed samples (duplicates allowed), 6779 have one accepting path, 2215 have two paths, and 442 have more, up to 324. The equality of two of these reported counts is incidental. Independently enumerating the 16-letter reverse half yields exactly 2375 distinct nonempty suffix support masks, so the naive reverse-subset seam is wider, not narrower.

To replay replace both reduce mode arguments with 2, change the row loop's upper bound from 170 to 20 (only the first 20 rows are needed), change the sample loop to four repetitions, and run benchmark(z,967754,968226). The upper bound 2359 and lower 2215 are finite exact numbers, at a specified cut, on the relaxed wheel language only.
