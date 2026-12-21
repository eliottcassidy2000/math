# The exact cut quotient is a graph coloring problem

Extend [Kaczynski's dynamic factorization](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md), [Riemann's semantic split](https://github.com/eliottcassidy2000/math/blob/b807fdb07a018ac0cbc23b973c20115eee0c0723/research/riemann-gilbreath-semantic-language-splits-beyond-single-nodes.md), [Neményi's anchored masks](https://github.com/eliottcassidy2000/math/blob/e944441544de103a928aaa1a2eb7ee2f921a6684/research/nemenyi-gilbreath-anchored-antichain-language-splits.md) and [Euler's wheel 2909](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md). A cut need not be a rectangle to admit a useful exact quotient.

## Theorem (any trimmed layered NFA, one cut)

For every prefix u, retain the nonempty set A(u) of cut vertices it reaches; for every suffix v the nonempty set B(v) supporting that suffix. Put an undirected conflict edge ab (a≠b) whenever some disjoint A(u), B(v) contain a,b respectively, in either order. Then a partition of the cut vertices into merged blocks preserves the full language **iff every block is independent in the conflict graph**.

Proof: after simultaneous identification within blocks, uv exists exactly when some block meets both A(u) and B(v). Every old word remains. Every originally missing word has disjoint masks, and so the new word exists precisely when two vertices linked by its conflict edge are identified. That establishes both directions simultaneously for any number of merged blocks. In particular the least possible quotient width *by identifying vertices of this cut* is its chromatic number. This is not the Boolean rank of the whole language matrix or the unrestricted minimum NFA width. Recompute profiles before quotienting another cut; the theorem is for one cut at a time.

The full-rectangle test is the edgeless case. The two-vertex equal-prefix or equal-suffix structural quotient is a sufficient safe merge, but may miss multiple independent sets. To compute conflicts using anchored antichains, for each a keep only inclusion-minimal reachable masks containing a, and do the dual for each b. If a disjoint pair containing a,b exists, it contains such an anchored-minimal pair (and conversely). This preserves all conflict edges, not just the full split verdict. Unanchored minima may discard the vertices whose conflict is being queried.

If the complement conflict graph is a matching of k edges and isolated vertices, the unique minimum partition joins precisely the k pairs, reducing width w to w-k, and there are precisely 2^k safe partitions. In the general case graph coloring can be bounded by any explicit proper coloring and clique. This is a graph structural dictionary for an exact arithmetic tensor seam, rather than a numeric analogy.

## Finite prime wheel experiment

Use the exact setup, make, reduce, foldNFA, singleton and count functions of [the bidirectional NFA replay](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md), changing P to 2909 and using the same indexed million-gap fixture. Enumerate the first 1200 ambiguous blocks of lengths 4–60 with forced endpoints. Fold each locally for up to ten stages, without any global dynamic merging of blocks. At each stage test cuts with at most 30 vertices and at most 256 reachable mask profiles per side (otherwise skip). Look only for nonrectangular cuts where greedy graph coloring improves width. This found 19 improving block-stage pairs.

One best witness: ranks 776446..776457; depth 8; cut after two of the three output cells. The exact 13 prefix and 9 suffix profiles, little-endian vertex bit masks, are:
```
A=8309,10519,2583,515,11,3959,2064,128,5124,1,8,20,2049
B=1537,1026,4300,8216,608,8608,288,1088,6144
```
Conflict graph is K14 minus the three disjoint pairs (5,6),(8,13),(10,12), zero-based. Its clique {0,1,2,3,4,5,7,8,9,10,11} and the pair merges prove the optimum 11. Direct enumeration of all 54 distinct three-letter output words before and after quotient gives identical sets. Structural suffix/prefix/suffix reduction alone has 23 vertices, max width 14, 84 edges; the exact partial quotient has 20 vertices, max width 11, 81 edges. The actual primes on the block, solely for fixture identification, are 11810789,11810791,11810803,11810833,11810857,11810879,11810947,11810963,11810987,11810999,11811001,11811043. The language construction uses endpoints, indexed mod-4 word and candidate wheel, not those interior magnitudes.

This is the first tested partial cut quotient in this run, not a new global wheel cutoff. It is a local exact improvement, and further global dynamic replay will have to price the cost of graph coloring and profile tracking.

## Replay supplement

After loading the cited base replay's functions, execute the following. All masks are exact 30-bit integers; null means the profile budget was exceeded, in which case no quotient is claimed.

```js

function profiles(G,cap=256){let S=new Set([1]),out=[S];for(let i=0;i<G.length-1;i++){
 if(!S||G[i+1].length>30){out.push(null);S=null;continue}
 let R=new Set();for(let m of S){let a=new Map();while(m){let bit=m&-m,j=31-Math.clz32(bit);m^=bit;for(let [v,k] of G[i][j])a.set(v,(a.get(v)||0)|(1<<k))}
 for(let x of a.values())R.add(x);if(R.size>cap)break}
 S=R.size>cap?null:R;out.push(S)}
 return out}
function conflict(A,B,w){let edges=new Int32Array(w);for(let a of A)for(let b of B)if(!(a&b)){let m=a;while(m){let bit=m&-m;edges[31-Math.clz32(bit)]|=b;m^=bit}m=b;while(m){let bit=m&-m;edges[31-Math.clz32(bit)]|=a;m^=bit}}return edges}
function colors(E){let col=[],order=[...E.keys()].sort((a,b)=>pop(E[b])-pop(E[a]));for(let i of order){let j=col.findIndex(x=>!(x&E[i]));if(j<0)col.push(1<<i);else col[j]|=1<<i}return col}
function pop(x){let c=0;while(x){x&=x-1;c++}return c}
function merge(G,i,C){let map=[];C.forEach((s,c)=>{while(s){let b=s&-s;map[31-Math.clz32(b)]=c;s^=b}});let H=G.map((lev,j)=>j===i?C.map(()=>[]):lev.map(row=>row.map(([v,k])=>[v,j===i-1?map[k]:k])));for(let j=0;j<G[i].length;j++)H[i][map[j]].push(...G[i][j]);return reduce(H,1)}
function inspect(G){let F=profiles(G),B=profiles(reverse(G)).reverse(),best=null;for(let i=1;i<G.length-1;i++){let w=G[i].length;if(w<2||w>30||!F[i]||!B[i])continue;let E=conflict(F[i],B[i],w),C=colors(E);if(C.length>1&&C.length<w&&(!best||w-C.length>best.w-best.C.length))best={i,w,C,profiles:[F[i].size,B[i].size]}}
return best}
function sieve(N){let M=16290089,s=new Uint8Array(M+1);for(let i=2;i*i<=M;i++)if(!s[i])for(let j=i*i;j<=M;j+=i)s[j]=1;let a=[],last=3;for(let i=5;i<=M&&a.length<N;i+=2)if(!s[i]){a.push((i-last)/2);last=i}return a}
let z=setup(2909,sieve(1048576)), tried=0,found=0,best=null;
for(let l=0;l<z.N&&tried<1200;l++){if(z.E[l]!==z.L[l]||z.E[l+1]===z.L[l+1])continue;let h=l+1;while(z.E[h]!==z.L[h])h++;if(h-l<4||h-l>60)continue;tried++;let G=reduce(make(z,l,h),1);
 for(let t=0;t<Math.min(10,h-l-2);t++){let r=inspect(G);if(r){found++;let before=count(G);let H=merge(G,r.i,r.C),after=count(H);if(!best||before.nodes-after.nodes>best.before.nodes-best.after.nodes){best={l,h,t,r,before,after, raw:[...z.pr.slice(l,h+1)]}}}G=reduce(foldNFA(G,20000),1);if(singleton(G))break}
}
return {tried,found,best};
```

## Unifying archive connections

* [Reflection-paired metagraph networks](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/metagraph_network_invariants_20261021/README.md): like the hidden potential denominator under terminal resistance, an individual marginal count cannot justify seam quotient. The conflict edges are the missing joint read.
* [Nonunit frieze pivot gauge](https://github.com/eliottcassidy2000/math/blob/main/research/frieze-nonunit-pivot-sl2-gauge-orbits.md): rank and scalar determinant do not preserve orbit information; the exact quotient needs the compatible classes. Here color classes play that role, with a concrete obstruction pair for each forbidden merge.
* [Recamán normalizer seam](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-recaman-normalizer-one-pair-cube-seam.md): exact relative symmetry readout need not generate the whole latent state. Here the quotient is licensed by full word equivalence, not latent-path recovery. 
* The 3 disjoint merges on 14 vertices exhibit a matching rather than a blanket collapse. This gives a precise way to combine the tournament metagraph grouping idea with arithmetic-language factorization. No equivalence to ordinary automorphism towers, absolute shtuka, or an infinite Gilbreath proof is asserted.
