# Nine chord cells, the nonzero mod-9 wedge, and a square-sum fold

December 8, 2026. A marked periodic-state conjugacy and an edge-preserving fold; neither identifies a digit orbit or a prime square-sum walk with a Hamiltonian path in an unmarked tournament.

## 1. Nine cell addresses and fifteen periodic states

The [six-vertex 21 test](https://github.com/eliottcassidy2000/math/blob/cbcb9247e4925ae8587cdc30fc2efc388dfafdf9/05-knowledge/results/tournament_matrix_odd_moore_ring_7_21_20261208.md) fixes a directed hexagon. Its nine free unordered chords form a **triangular prism**: the six span-two chords give even and odd triangles, and the three diameters are the matching rungs.

There is an arithmetic model of exactly this object. In the one-eighth multiplication-table wedge of modulus 9 retain unordered pairs, repetition allowed, from the sign representatives \(1,2,3,4\). There are ten slots; **delete the unique zero product \((3,3)\)**. Simultaneous folded doubling has three triples of surviving slots:
\[
 \{(1,1),(2,2),(4,4)\},\
 \{(1,2),(2,4),(1,4)\},\
 \{(1,3),(2,3),(3,4)\}.
\]
The first two triples are the two triangles, matching equal folded products in \(\{1,2,4\}\) across the rungs. The third triple indexes the rungs in the operand phases \(1,2,4\), matching a rung \((a,3)\) to the two triangle sites of folded product \(a^2\); its folded output is **constantly 3**. The arithmetic reason to keep the operands marked is that this whole orbit would otherwise collapse to one. Doubling before the sign quotient has order 6 mod 9, while after it the order is 3 because \(2^3=-1\bmod9\). This modular clock does not determine legal Collatz branches: a lift by the odd modulus 9 can reverse the parity of the starting integer.

The decimal cube-of-digits map has [nine positive attractors](https://www.emis.de/journals/INTEGERS/papers/n48/n48.pdf), but **15 positive periodic integers** (five fixed points, two two-cycles, two three-cycles). The following realizes the whole periodic permutation on the marked prism, not just its cycle count:

* A triangular chord is labeled by the opposite vertex of its triangle. In folded product order \(1,4,2\), place \(55,250,133\) on the diagonal triangle and \(160,217,352\) on the off-diagonal triangle. The digit-cube step is exactly the unit-triangle rotation. Modulo 9 the words are \((1,7,7)\) and \((7,1,1)\), complementary across every rung. These are the only attractors with nonconstant residue mod 9.
* Expand each rung into the three states \((0,+,-)\) meaning absent, either oriented contact. Protect the rung with identity operand \((1,3)\): its three fixed labels are \(153,371,407\). The \((2,3)\) rung has labels \(1,136,244\); the \((4,3)\) rung has \(370,919,1459\). Keep 0 fixed on these two rungs and exchange the signs, giving the two actual digit-cube two-cycles. The antipodal chart is a partial-matrix state chart, not an extra option allowed in a completed tournament.
* This separates mod-3 basins exactly: the protected rung gives the one residue-0 fixed state and the two residue-2 fixed states; everything else is residue 1.

In the resulting permutation the triangles rotate while the rung addresses themselves stay put. This is an exact **marked** encoding, not uniform multiplication on the entire wedge; uniform simultaneous doubling rotates the rung addresses too. It is also not a vertex automorphism of the prism: fixing every rung setwise cannot rotate the two triangles. Thus the equal number nine comes from aggregation on the triangles and splitting at the rungs, not nine unchanged labels.

## 2. The first twelve square-sum vertices fold onto that prism

The three components of the square-sum graph on \(1,\ldots,12\) are the paths
\[
 8-1-3-6-10,\qquad2-7-9,\qquad12-4-5-11.
\]
Hence their vertex counts are \(5,3,4\) and there are exactly nine edges. The leaves are \((2,8,9,10,11,12)\), and the six internal sites are \((1,3,4,5,6,7)\). Identify each leaf with one internal site, bijectively; every resulting degree is three if no loop or doubled edge is created.

One clean fold sends the leaves, in order, to \((5,7,6,4,1,3)\). The resulting triangles are \(\{1,5,7\}\) and \(\{3,4,6\}\), with matching rungs; this is the nine-chord prism. **Changing only the assignments of leaves 11 and 12** replaces edges \(5-1,4-3\) by \(5-3,4-1\). The graph is now \(K_{3,3}\), parts \(\{1,5,6\}\) and \(\{3,4,7\}\). The swapped contacts are both square-16 edges, so all named square degrees remain unchanged. This is a literal square-sum analogue of the old two-edge metagraph switch: color degrees agree while the two triangles disappear.

An exhaustive check of the \(6!\) folds gives **56 simple prisms and 8 simple \(K_{3,3}\)'s**. Literal square labels have multiplicities \((1,4,4)\) for \(4,9,16\). They cannot remain three proper matching colors after folding: a matching on six vertices has size at most three, so at least two labels must change. The displayed two folds attain that bound by recoloring the original edges \(2-7\) and \(6-10\) to the underfilled color. The 2-switch itself does not require changing either of those labels, and preserves degrees even in the original labels.

## 3. What the first 25 primes do to the fold

On distinct odd primes a square-sum edge has even square sum, hence endpoints in opposite classes modulo 4. Every prime joined to 2 by a square-sum edge is \(3\bmod4\), so put 2 on the \(1\bmod4\) side. In fact both reciprocal Legendre readings of an odd-prime edge are \(+1\), since each endpoint is a nonzero square mod the other. The parity-corrected orientation of the [twin-edge work](https://github.com/eliottcassidy2000/math/blob/ffc2e3f2680e94f620b4ee828662e1a400386c08/05-knowledge/results/twin_aliquot_signed_contacts_chair44_20261208.md) directs these edges from the \(1\bmod4\) class to the \(3\bmod4\) class. Thus the prime-restricted square graph is bipartite, and its corrected edge directions form a cut. Its cycles are undirected even cycles, not directed odd cycles; the prism's triangles cannot come from that prime-as-vertex restriction.

For the first **25** primes, through 97, the graph has sides \(12,13\), 24 edges, one 22-vertex component and isolated primes \(37,43,67\). Its cycle rank is three. In order of introduction the three rank increments are at primes **59, 83, 97**, ranks **17,23,25**; a chronological spanning-forest replay gives fundamental cycle lengths \(8,8,6\) respectively. The early nine primes end at 23 and this induced prime graph is still a forest then. The 25th prime closes a six-cycle, but that is not the same as the square-sum Hamiltonian threshold for the initial segment of integers.

## 4. Zsigmondy: inherited factors are not necessarily usable strong components

Under ordered join, the odd path totals multiply. The corresponding abstract-ring product is a mixed-radix successor (carry on wrap); rotating both coordinates simultaneously gives lcm and usually does not implement the ordered join. In particular a ring of length 7 or 21 would require a single nontrivial strong core at that length, as 7 cannot appear as a proper factor; the [nine-cell exclusion](https://github.com/eliottcassidy2000/math/blob/cbcb9247e4925ae8587cdc30fc2efc388dfafdf9/05-knowledge/results/tournament_matrix_odd_moore_ring_7_21_20261208.md) and the order-seven lower bound 25 rule both out.

[Zsigmondy's](https://zenodo.org/records/2131326) exceptional \(2^6-1=63=9\cdot7=3\cdot21\) has no fresh prime. Nevertheless **every 63-path tournament has a 63-path strong component**, since either nontrivial factorization would need a core of height 7 or 21. The previous [physical census](https://github.com/eliottcassidy2000/math/blob/0a32dff4df9f15d172daff7b708d64a62ace7bf2/05-knowledge/results/chanpak_six_slots_and_63_signed_path_bijections_20261208.md) places the resulting core at order eight. This is a useful translated boundary: arithmetically old prime factors can demand a new indivisible construction, because they cannot be grouped into usable old tournament counts. The other direction already fails at \(2^3-1=7\), a genuinely fresh prime without any tournament count.

More generally, any ordered join of strong cores of bounded order \(M\) uses only a finite bank of prime divisors. For every \(j>1\) other than six, a [primitive prime of \(2^j-1\)](https://zenodo.org/records/2131326) has order \(j\), so it never occurs at another first exponent. Only finitely many \(j\) can therefore give such a bounded-core realization. For example, \(j\ge M!\) with \(j>6\) is already excluded from that bounded-core architecture because a primitive prime is at least \(j+1>M!\). This is a restriction on generating witnesses by concatenation, not a nonattainment theorem for unrestricted tournaments.

## JavaScript replay

```js
const ok=b=>{if(!b)throw Error("certificate failed");};
const C=[[1],[153],[370],[371],[407],[136,244],[919,1459],[55,250,133],[160,217,352]];
const cube=n=>[...String(n)].reduce((s,a)=>s+(+a)**3,0);
const got=new Set();
for(let k=1;k<=2916;k++){
 const path=[],seen=new Map();let n=k;
 while(!seen.has(n)){seen.set(n,path.length);path.push(n);n=cube(n);}
 const q=path.slice(seen.get(n)),i=q.indexOf(Math.min(...q));got.add([...q.slice(i),...q.slice(0,i)].join());
}
ok(got.size===C.length&&C.every(p=>got.has(p.join())));
ok(C.filter(p=>p.some(x=>x%9!==p[0]%9)).length===2);
const E=[[1,3],[1,8],[2,7],[3,6],[4,5],[4,12],[5,11],[6,10],[7,9]],
 L=[2,8,9,10,11,12],I=[1,3,4,5,6,7];
function* perm(v){if(!v.length){yield [];return;}for(const a of v)for(const x of perm(v.filter(z=>z!==a)))yield [a,...x];}
const key=(a,b)=>a<b?a+","+b:b+","+a;
const counts=[0,0];
function fold(m,color=false){
 const f=x=>L.includes(x)?m[L.indexOf(x)]:x;
 const R=E.map(([a,b])=>[f(a),f(b)]);
 if(R.some(([a,b])=>a===b)||new Set(R.map(([a,b])=>key(a,b))).size!==9)return -1;
 const A=new Set(R.map(([a,b])=>key(a,b)));let t=0;
 for(const a of I)for(const b of I)for(const c of I)if(a<b&&b<c&&A.has(key(a,b))&&A.has(key(a,c))&&A.has(key(b,c)))t++;
 if(color){
  const col=[4,9,4,9,9,16,16,4,16];
  for(const a of I)ok(R.flatMap((e,i)=>e.includes(a)?[col[i]]:[]).sort((x,y)=>x-y).join()==="4,9,16");
 }
 return t===2?0:1;
}
for(const m of perm(I)){const t=fold(m);if(t>=0)counts[t]++;}
ok(counts.join()==="56,8");
ok(fold([5,7,6,4,1,3],true)===0&&fold([5,7,6,4,3,1],true)===1);
function isPrime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const P=Array.from({length:96},(_,i)=>i+2).filter(isPrime), forests=new Map(P.map(p=>[p,[]]));
const stages=[];let edges=0;
for(const b of P)for(const a of P)if(a<b&&Number.isInteger(Math.sqrt(a+b))){
 edges++;const seen=new Map([[a,0]]);
 for(const [v,d] of seen)for(const w of forests.get(v))if(!seen.has(w))seen.set(w,d+1);
 if(seen.has(b))stages.push([b,seen.get(b)+1]);
 else{forests.get(a).push(b);forests.get(b).push(a);}
}
ok(edges===24&&stages.join()==="59,8,83,8,97,6");
console.log({attractors:got.size,folds:counts,primeStages:stages});
```
