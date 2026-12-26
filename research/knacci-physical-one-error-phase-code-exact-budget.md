# Exact one-error literal phase bank for the odd k-nacci clock

26 December 2026. Extends the [two-phase coordinate law and optimal noiseless bank](https://github.com/eliottcassidy2000/each-problem/commit/358e6d5e5d4569f50019b348127c207b48556b72). Let k>=3 be odd, h=k+1. The original companion M has first row all ones and subdiagonal ones; entries are read in this physical basis. The whole trace clock at precision 2 is constant. We obtain the **exact optimal fixed bank correcting one arbitrary wrong binary coordinate at precision 2**:
```
ceil((6h-1)/5).
```
All attaining constructions below use distinct physical entries, not repeated probes or a changed basis. Higher-precision correction with repeated probes has a separate simple sharp bound.

## 1. Literal coordinates as edges of a phase graph

Append to a vector the sum of its k entries over F2. This embeds it into the h-coordinate even-parity hyperplane. Multiplication by M is the right cyclic shift of that extended vector. Original coordinate column c corresponds to ones in positions c,k (zero-based). Consequently (M^t)_(i,c) mod 2 is precisely the membership indicator of
```
{(i-c) mod h, (i-k) mod h}.
```
Every unordered pair of distinct phases occurs: choose a nonzero endpoint s to be i-k modulo h, set i=s+k mod h (not k), and c=i-other mod h (not k). Thus any simple graph on the phases gives a distinct-entry bank. A general bank of repeated reads or multiple physical entries realizing the same phase pair is a multigraph. For phase vertices v,w its incidence-code distance is
```
dist(v,w)=deg(v)+deg(w)-2m(v,w).
```
Correction of one wrong coordinate is exactly minimum distance at least 3, since the radius-one Hamming balls must be disjoint. This is a statement about the finite phase orbit, not the full trace-pairing kernel.

## 2. Lower bound, valid even with repeated entries

Consider any multigraph with minimum phase-code distance 3. At most one vertex has degree below 2, and no two degree-2 vertices are adjacent (their sum minus twice edge multiplicity would be at most 2).

**No degree below 2.** Let A be the number of degree-2 vertices and B=h-A the number of higher-degree vertices. Twice the number m of reads is at least 2A+3B=2h+B. Since the degree-2 vertices form an independent set, the higher-degree vertices must also supply at least 2A incident stubs, so 2m>=4A. Taking respectively 4/5 and 1/5 of these inequalities gives
```
2m >= (12h)/5.
```
**One degree-1 vertex.** Its unique neighbor has degree at least 4, and no degree-2 vertex is adjacent to the leaf or another degree-2 vertex. With A degree-2 vertices and B=h-1-A higher-degree vertices, the exceptional neighbor contributes one extra degree above 3. Therefore 2m>=1+2A+3B+1=2h+B and 2m>=2+4A=4h-2-4B. The same combination gives 2m>=(12h-2)/5.

**An isolated vertex.** All other degrees must be at least 3; m>=ceil(3(h-1)/2). For even h>=4 this is at least ceil((6h-1)/5), including h=4 directly.

Hence every bank uses at least ceil((6h-1)/5). Parallel probes cannot improve this bound.

## 3. Attainment by a simple graph at all even h

First construct the no-leaf bank at cost ceil(6h/5). Set B=ceil(2h/5), A=h-B. Make a loopless multigraph on B high owners with A edges whose degrees are as equal as possible. To construct it, give the owners floor(2A/B) or ceil(2A/B) stubs, sorted by owner. Pair the first half of the 2A stubs with the second half in order. No pair has the same owner because each owner has at most A stubs. All degrees here are 2 or 3: B<=h/2 and 2A<=3B. Subdivide every skeleton edge once by a different degree-2 vertex. This is a **simple graph** even when the skeleton has parallel edges.

There are D=3B-2A=5B-2h owners of degree 2 (0<=D<=4). Raise their degrees to 3 by pairing these deficit owners with one ordinary edge each. If one owner remains, connect it to any other high owner. No high-high edge existed before; the last owner was unused, so the graph remains simple. Resulting higher degrees are >=3, and degree-2 vertices are independent. Any pair has incidence distance >=3. The edge total is
```
2A+ceil(D/2)=h+ceil(B/2)=ceil(6h/5).
```
This equals the lower bound except when h=1 mod 5.

For h=1 mod 5 (even h>=6), use one leaf, B=2(h-1)/5 even high owners, and A=3(h-1)/5 degree-2 vertices. The loopless skeleton is cubic (use the sorted-stub pairing above, including the B=2 triple-edge skeleton). Subdivide all A edges and attach the extra leaf to one owner, raising that owner's degree to 4. The leaf-neighbor distance is exactly 3, all others involving the leaf at least 3, and the remaining distances obey the previous degree rule. This simple bank has
```
2A+1=(6h-1)/5
```
edges, attaining the bound. In particular h=4 needs 5 reads and h=6 needs 7. The one-leaf optimization is essential at h=6,16,26,..., not a uniform cubic graph rule.

## 4. Higher precision: arbitrary errors and erasures with repeated probes

For a>=2 assume a clean complete k-consecutive trace read has determined the phase modulo P=h*2^(a-2), leaving only M^t and M^(t+P) modulo 2^a. The [exact collision formula](https://github.com/eliottcassidy2000/each-problem/commit/7af2d71fdd4cab920b82a82978d12ffb829810ce) says a coordinate's distinguishing mask is the symmetric difference of its two-phase support and the one-step translate, with another common translate for a>=3. Thus a coordinate distinguishes at most four residues of t mod h.

If e reads can be wrong and s distinctly reported erased, put d=2e+s+1. A fixed additional bank needs at least ceil(d*h/4) coordinate probes: each of the h possible phases must lie in at least d masks. This number is sufficient when repeated probes are permitted (independent instances in the error budget), uniformly in a. Partition the h residues into adjacent dominoes starting at 0,2,...,h-2. Give every domino d slots; if the number of slots is odd add a spare to the first domino. Sort slots by domino and pair the halves. With h/2>=2 no domino pairs itself. For each pair choose a literal coordinate whose support consists of the two domino starts. Its mask is the union of those two dominoes, up to the common phase translation. The resulting bank covers every phase at least d times and has exactly ceil(d*h/4) probes. This proves the error/erasure bound for repeatable readings, NOT the same optimum for a bank forced to use all distinct coordinates, which is a separate constraint once d>1. After the clean trace if phase-dependent choice is allowed, d repeated reads of one differing coordinate suffice and are necessary.

## 5. Exact replay

The following standalone checks construct simple mod-2 banks at every even h=4..200 and verify 671,649 phase-pair distances. Exhausting all 2^6 and 2^15 simple graphs confirms the minima at h=4 and 6, with 6 and 120 optimal labeled graphs respectively.

```js

function oneErrorGraph(h){
 let edges=[],low,high,leaf=-1;
 if(h%5===1){let b=2*(h-1)/5;let a=h-1-b;low=a;high=b;leaf=h-1;}
 else {high=Math.ceil(2*h/5);low=h-high;}
 let D=Array.from({length:high},(_,i)=>Math.floor(2*low/high)+(i<2*low%high?1:0));
 let slots=[];for(let i=0;i<high;i++)for(let j=0;j<D[i];j++)slots.push(low+i);
 for(let i=0;i<low;i++){let s=slots[i],t=slots[i+low];if(s===t)throw Error("loop");edges.push([i,s],[i,t])}
 if(leaf>=0)edges.push([leaf,low]);else{
  let deficit=Array.from({length:high},(_,i)=>low+i).filter((v,i)=>D[i]===2);
  while(deficit.length>=2)edges.push([deficit.pop(),deficit.pop()]);
  if(deficit.length){let v=deficit.pop();edges.push([v,v===low?low+1:low]);}
 }
 return edges;
}
let all=0;
for(let h=4;h<=200;h+=2){let edges=oneErrorGraph(h),deg=Array(h).fill(0),seen=new Set;
 for(let [i,j] of edges){let e=[Math.min(i,j),Math.max(i,j)].join(",");if(seen.has(e))throw Error("duplicate");seen.add(e);deg[i]++;deg[j]++}
 if(edges.length!==Math.ceil((6*h-1)/5))throw Error(JSON.stringify({h,len:edges.length}));
 for(let i=0;i<h;i++)for(let j=i+1;j<h;j++){if(deg[i]+deg[j]-2*(+seen.has(i+","+j))<3)throw Error("distance");all++}
}
let counts=[];
for(let h of [4,6]){let pairs=[];for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)pairs.push([i,j]);let best=99,opts=0;
for(let m=0;m<1<<pairs.length;m++){let d=Array(h).fill(0),n=0;for(let e=0;e<pairs.length;e++)if(m>>e&1){let [i,j]=pairs[e];d[i]++;d[j]++;n++}if(n>best)continue;if(pairs.every(([i,j],e)=>d[i]+d[j]-2*(m>>e&1)>=3)){if(n<best){best=n;opts=0}opts++;}}
counts.push({h,best,opts})}
console.log({all,counts});

```

Direct physical companion checks at odd k=3..25, a=1..5 were additionally made for all h representative phases and all k^2 entries (299,380 exact comparisons). The higher-precision slot construction checked 5,980 phase/signature incidences across odd k=3..41 and d=1..6, including both common shifts and the noiseless mod-2 constructions. No numerical eigenvalue approximation is needed.

## 6. Archive mechanism and boundary

The [March S90aq source](https://github.com/eliottcassidy2000/math/commit/1efff7e7572b90573a3471f19840f9c61a608f5a) literally constructs the first-row/subdiagonal companion; preserving those coordinates matters. The [marked phase fault budget](https://github.com/eliottcassidy2000/math/blob/bc7bccf0ab03b9c5409fba2668e6dc69fb50bb6d/research/ramanujan_marked_smith_independent_phase_fault_budget.md) prices named reads rather than just the size of a hidden fiber. The [period-versus-cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) similarly distinguishes the return period from a complete observer lattice.

This is a literal incidence-code proof on the physical matrix orbit. An arbitrary linear measurement, a corrupted trace, a distinct-only higher-precision bank, and correction of several errors at precision 2 have different optimization problems. No Collatz, Gilbreath, Chan–Pak or all-Mersenne-prime claim.
