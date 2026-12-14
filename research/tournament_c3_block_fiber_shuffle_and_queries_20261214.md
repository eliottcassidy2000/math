# The cyclic-triple deck with oriented blocks: shuffles, not arbitrary bits

**Exact.** Partition the labeled vertices of a finite tournament into nonempty color classes. The report consists of the full unsigned cyclic-triple deck and the complete labeled tournament induced on each color. For two colors of sizes n and m, the largest compatible fiber is binomial(n+m,n), attained exactly for the empty cyclic deck (among realizable reports). The entire two-color fiber is a product of ordinary shuffle lattices. Thus the n-by-m cross-arc array has nm slots, but at the largest fiber its legal words are the monotone paths in an n-by-m rectangle, not arbitrary slot assignments. All nm comparisons are nonetheless required for universal fixed-batch recovery in that fiber.

The input is [Boussaïri–Chergui–Ille–Zaidi, Theorem 11 and Corollary 57](https://cdm.ucalgary.ca/article/view/67935), with the orientation criterion of [Boussaïri–Ille–Lopez–Thomassé (2004)](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf). The archive already records the unconditioned fiber in the [October modular tree atlas](https://github.com/eliottcassidy2000/math/blob/cfcc2cc550c421d6f594604a7038bac238ac4e8a/05-knowledge/results/a000568_intransitivity_families_20261026/INTRANSITIVITY.md), and the [anchored cut-clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/4df4a4028ba0832d61b271d404db0d036d2d88d4/abstract-concepts/cyclic-triple-deck-to-anchored-cut-clock.md) compares a different refinement. Here the new conditioning is an arbitrary partition into completely oriented blocks. It neither reports signed traces nor assumes regularity.

## 1. Exact factorization, including more than two colors

Start with one compatible realization. The cited decomposition gives the common strong-module tree: at each linear node independently permute its children; at each prime node independently retain or dualize its quotient. Every arc is decided at the unique lowest common ancestor of its endpoints. Give each child its support, the set of colors appearing below it.

* At a linear node, every pair of children whose supports overlap must retain its reference relative order: one within-color arc already sees their entire quotient comparison. Take the transitive closure of these precedence constraints to get a poset P on the children. Any linear extension is allowed, since it preserves every within-color arc at that node, and accounts for the whole report there.
* At a prime node, an overlap between any two supports forbids the dual. Otherwise either sign is allowed, since no within-color arc sees the quotient.

Hence the fiber cardinality is the product of e(P) over linear nodes times 2^b, with e(P) the number of linear extensions and b the number of unpinned prime nodes. This proves independence of the factors, rather than merely counting candidate choices.

For two colors all prime nodes are pinned: a prime node has at least three children and pairwise disjoint nonempty supports are impossible. At a linear node, bichromatic children are comparable with every child. In each gap between successive bichromatic children, the monochromatic children of each color form their own chain, and the cross pairs are incomparable: every step in a precedence path inside the gap stays in its color, and a chain cannot detour across a gap boundary. Thus a gap with a and b pure children contributes binomial(a+b,a); its ambiguity is the ideal lattice of the a-by-b grid. If a pure child contains multiple vertices, an inversion between children U,V moves all |U||V| corresponding entries together, not just one. This yields the edit generating function from the all-left-then-all-right gap baseline by weighting its grid cells with |U||V| (ordinary Gaussian binomial when the weights are 1), independently multiplying across gaps. A three-singleton cyclic report illustrates the first genuinely different case: the three colors now allow a free prime bit.

## 2. Multinomial bound and equality

For color sizes n_1,...,n_k with k at least two, the fiber is at most the multinomial (sum n_i)! / product n_i!. To see it, recursively concatenate leaf lists at each node. Use a linear node's chosen child order. At a prime node use a fixed order of its labeled children, or its reverse when its free bit is flipped. Different choices give different total leaf orders, since the child sublists are visible and nonempty. Every color has a fixed internal leaf order throughout this construction: if it occurs in two children, their relative order was pinned at a linear node, and the prime node could not have a free bit. Thus the map injects into the shuffles of k fixed chains.

An empty deck reaches the bound by actual shuffles of the fixed transitive blocks. Conversely if a proper nonsingleton strong module M exists, all image orders keep it contiguous but some color shuffle separates two of its vertices by a vertex outside. For monochromatic M, choose an outside vertex of another color. For mixed M, choose an outside vertex z. If its color is absent in M, simply place z between two members. If present, take u of its color in M and v of a different color in M, and place v on the other side of z from u. Each specified subsequence respects the individual color chains and extends to a shuffle. If no such proper module exists, the root is linear or prime. A prime root has at most two possibilities, strictly fewer than the multinomial for at least three vertices and two colors. This establishes the equality case.

## 3. Exactly which extra comparisons to retain

A fixed extra batch must read one representative arc for every unordered incomparable pair of children in each linear poset, and one arc across children for each free prime node. These reads suffice. They are necessary individually: for an incomparable pair x,y, list all strict predecessors of either first, then put x and y consecutively and complete the extension. Swapping x,y changes only this quotient comparison, and the entire change is the rectangle of arcs between those children. At a prime node its one bit can change independently of all other nodes. These are disjoint requirements; one raw arc cannot serve twice. For two colors the fixed cost is therefore the sum of ab over the gaps.

For a specified realization the smallest comparison certificate uses only consecutive incomparable children in its realized linear orders, plus one arc per free prime. All these consecutive pairs must be read (the adjacent-swap witness), and together with the poset they force the entire linear order. This is not a worst-case adaptive bound. In a balanced or almost balanced shuffle gap, alternating children give a realization with a+b−1 consecutive incomparable pairs, and the usual two-list merge achieves a+b−1 queries, so the adaptive bound is sharp there. In K4 with two known ordered pairs and empty cyclic deck this is six orientations, four fixed reads, and three adaptive reads, not 16 orientations. One known core of n vertices and two marked newcomers with their mutual arc fixed has worst fiber binomial(n+2,2); its worst fixed batch is 2n.

## 4. Constructive starting point for two blocks

One need not enumerate orientations to find the first reference. Set x_(a,b)=1 for a→b, with a in the first block and b in the second. If a→a' within the first block, the triple (a,a',b) is cyclic exactly for (x_(a,b),x_(a',b))=(0,1). An unflagged triple therefore gives x_(a',b)≤x_(a,b); a flagged one pins both bits. If b→b' in the second, (a,b,b') is cyclic exactly for (x_(a,b),x_(a,b'))=(1,0), giving the opposite ruled comparison for an unflagged triple. Check internal flags against the supplied blocks. For the remaining constraints, propagate forced 1's along implications; a forced 0 reached from a forced 1 is a certificate of incompatibility, otherwise set the unreached bits to 0. This provides a starting chart for the modular-tree computation and explains directly why a constrained binary grid appears.

## Replay

Exhaustive labeled tournaments through six vertices, for each two- or three-color size partition: 145,081 reports, 46,983 queried coordinate classes. The replay compares direct grouping by report against the decomposition size on the nontrivial fibers, then checks all predicted fixed reads together and whether deleting each one loses injectivity. At K4, for the 2+2 split, the fiber histogram is 24 singletons, eight doubletons and four size-six fibers; for 1+3 it is 24 singletons, eight doubletons and six size-four fibers.

```javascript
const pop = x => x ? 1+pop(x&(x-1)) : 0;
const lo = x => 31-Math.clz32(x&-x);
const ck = (v,msg) => { if (!v) throw Error(msg); };
function census(sizes) {
  const n=sizes.reduce((a,b)=>a+b,0), all=(1<<n)-1;
  const col=sizes.flatMap((s,i)=>Array(s).fill(i)), pair=[], triple=[];
  const idx=Array.from({length:n},()=>Array(n).fill(-1));
  for(let j=1;j<n;j++) for(let i=0;i<j;i++){
    idx[i][j]=idx[j][i]=pair.length; pair.push([i,j]);
  }
  for(let k=2;k<n;k++) for(let j=1;j<k;j++) for(let i=0;i<j;i++)triple.push([i,j,k]);
  const cross=pair.reduce((m,[i,j],e)=>m|((col[i]!==col[j]?1:0)<<e),0);
  const A=(x,i,j)=>((x>>idx[i][j])&1) ^ +(i>j);
  const groups=new Map();
  for(let x=0;x<(1<<pair.length);x++){
    let h=0;
    triple.forEach(([i,j,k],t)=>{
      const a=A(x,i,j);
      if(a===A(x,j,k) && a===A(x,k,i)) h|=1<<t;
    });
    const key=h*(1<<pair.length)+(x&~cross);
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push(x);
  }
  const hist={}, tests={reports:groups.size, nontrivial:0, maximum:0, readClasses:0};
  for(const fiber of groups.values()){
    const len=fiber.length; tests.maximum=Math.max(tests.maximum,len);
    hist[len]=(hist[len]||0)+1;
    if(len===1) continue;
    tests.nontrivial++;
    const ref=fiber[0], modules=[];
    for(let m=1;m<=all;m++){
      let ok=true;
      for(let j=0;j<n&&ok;j++) if(!((m>>j)&1)){
        for(let a=m&(m-1);a;a&=a-1) if(A(ref,lo(m),j)!==A(ref,lo(a),j)){ok=false;break;}
      }
      if(ok)modules.push(m);
    }
    const strong=modules.filter(m=>modules.every(l=>!(m&l) || !(m&~l) || !(l&~m)));
    const colors=m=>col.reduce((s,c,i)=>s|(((m>>i)&1)<<c),0);
    const flag=(a,b)=>1<<idx[lo(a)][lo(b)];
    let count=1, reads=[];
    for(const m of strong) if(pop(m)>1){
      const children=strong.filter(c=>c!==m && (c&m)===c &&
        !strong.some(d=>d!==c&&d!==m&&(c&d)===c&&(d&m)===d));
      const r=children.length, v=children.map(lo);
      const score=v.map(i=>v.reduce((s,j)=>s+(i===j?0:A(ref,i,j)),0));
      const linear=new Set(score).size===r;
      if(!linear){
        if(children.every((c,i)=>children.slice(i+1).every(d=>!(colors(c)&colors(d))))){
          count*=2; reads.push(flag(children[0],children[1]));
        }
        continue;
      }
      const sorted=children.slice().sort((c,d)=>score[children.indexOf(d)]-score[children.indexOf(c)]);
      const succ=sorted.map((a,i)=>sorted.reduce((s,b,j)=>s|((i<j && (colors(a)&colors(b)))?1<<j:0),0));
      for(let i=r-1;i>=0;i--) for(let j=i+1;j<r;j++) if((succ[i]>>j)&1)succ[i]|=succ[j];
      const dp=Array(1<<r).fill(0);dp[0]=1;
      for(let mask=0;mask<(1<<r);mask++)for(let j=0;j<r;j++)
        if(!(mask&(1<<j)) && !(succ[j]&mask))dp[mask|(1<<j)]+=dp[mask];
      count*=dp[(1<<r)-1];
      for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)
        if(!((succ[i]>>j)&1))reads.push(flag(sorted[i],sorted[j]));
    }
    ck(count===len,'fiber size');
    const readMask=reads.reduce((s,e)=>s|e,0);
    ck(new Set(fiber.map(x=>x&readMask)).size===len,'read sufficiency');
    for(const e of reads)ck(new Set(fiber.map(x=>x&(readMask^e))).size<len,'read necessity');
    tests.readClasses+=reads.length;
  }
  return {sizes,...tests,...(n===4?{hist}:{})};
}
const results=[];
for(let n=2;n<=6;n++)for(let a=1;a<=n/2;a++)results.push(census([a,n-a]));
for(let n=3;n<=6;n++)for(let a=1;a<=n/3;a++)for(let b=a;b<=(n-a)/2;b++)results.push(census([a,b,n-a-b]));
console.log(JSON.stringify(results));
```

This is a labeled fiber and query theorem, not an identity between raw matrix arrays and unrooted A000568 vertices. An action by within-block automorphisms can change unrooted multiplicities; its compatibility with the shuffle factors is a separate next test. No Erdős or absolute-shtuka conjecture is resolved here.
