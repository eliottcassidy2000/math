# Three children, a parent, and the deleted divisor

**PROVED:** an exact deficiency law over integers and polynomial rings, uniform over every bounded observation; a strict alternating shell theorem at every finite degree; a binary-matrix edge codec for the three four-vertex carriers. **FINITE-EXACT:** a joint static decoder of reciprocity and the excluded full-divisor leaf on the actual ten merged nodes, and the best reflection-orbit coverage in the specified depth-three prefix charts.

Inherit the [four-node trijection](trijection_four_nodes_three_edges_20261020.md), [nested ternary tree and Moore/Berggren distinction](nested_bucket_ternary_moore_cover_berggren_20261208.md), [binary matrix charts](binary_clock_paley_mahler_20261207/README.md), [64/20/10 clocks](aliquot_20_metagraph_10_radix9_64_first_return_20261209.md), and [Ferrers reciprocity and signed aliquot](reciprocity_ferrers_signed_aliquot_metagraph_20261209.md). The new coordinate is **deficiency from the full divisor**, not just its sign.

## 1. The missing parent is a projection, not a change of weights

For a prime \(p\), let \(L_m=\sum_{a=0}^{2m}(\chi(p)p)^a\), with \(\chi(p)=-1\) at odd primes \(3\bmod4\) and \(+1\) elsewhere. The new allocation row has three disjoint children:
\[
 L_{m+1}=1+\chi(p)p L_m+p^{2m+2}.
\]
The middle child is the old row, shifted one slot and with its full signed mass transported. For several named squarefree primes the product expands as a ternary prefix tree. Each internal node is an entire cylinder, *not* a fourth allocation. The complete depth-\(k\) rooted tree has \((3^{k+1}-1)/2\) nodes and one fewer edge; an internal non-root vertex has one parent and three children. The distinguished full-divisor leaf takes the rightmost choice at every step. Removing it is a **single global subtraction**. Deleting the rightmost child at every prime instead removes all words that are maximal at *any* prime, a different operator.

For powers the append recurrences for both orientations are homogeneous with a constant state if desired: in normalized deficiency weights \(H_m=L_m/p^{2m}\), one has \(H_{m+1}=1+\chi(p)/p+p^{-2}H_m\). This form peels off deficiency 0 and 1, passing all old tails through a positive two-unit shift. The two recursions are different decompositions of the same row (central child vs translated tail).

## 2. The deficiency law produces the exact transfer and its failure

Write \(B=M^2/A\) for a divisor's deficiency and
\[
 B=U^2V\quad(V\text{ squarefree}),\qquad
 \rho(B)=UV=\prod_p p^{\lceil v_p(B)/2\rceil}.
\]
The pair \(U,V\) need not be coprime. Then \(B\mid M^2\) iff \(\rho(B)\mid M\). The sign is \(\chi(B)=\chi(V)\), since \(\chi(M^2)=1\). Full divisor is precisely \(B=1\).

For integers sum over \(M\le X\) and divide by \(X^3/3\). The exact positive weight on \(B\) is
\[
 \mu_X(B)=\frac{3}{X^3B}\sum_{\substack{M\le X\\ \rho(B)\mid M}}M^2 .
\]
As \(X\to\infty\), its limit is \(1/(B\rho(B))=U^{-3}V^{-2}\), with total variation in the unnormalized sense bounded by \(O(\log(2X)/X)\). For \(\rho(B)\le X\) the elementary sum of squares gives pointwise error \(O(1/(XB))\); sum using \(B\le X^2\). The missed tail is bounded by \(\sum_{UV>X}U^{-3}V^{-2}=O(1/X)\). The estimate is uniform for **every** bounded observation of \(B\) (even if the observation changes with \(X\)); insert its sign or any numerator mask afterward. After total normalization the limit consists of independent \(U,V\), one cube-weighted and one squarefree square-weighted. Removing the single \(B=1\) atom and renormalizing recovers the 28.45% figure. This proves a local law for every marked move of the observer, not just an aggregate polarity.

Over \(\mathbb F_q[t]\), take all factors monic, all roots \(M\) of degree \(n\), and normalize by \(q^{3n}\). The exact positive weight on \(B\) is **the same operator with norms**:
\[
 \mu_{q,n}(B)=q^{-\deg B-\deg\rho(B)}\,{\bf1}_{\deg\rho(B)\le n}.
\]
Indeed the root multiplicity is \(q^{n-\deg\rho(B)}\); there is no integer summation error. The unseen total tail is \(O_q(q^{-n})\): after \(u=\deg U\) and \(v=\deg V\) are summed, it is bounded by \(\sum_{u+v>n}q^{-2u-v}\). This transfers the factorization into a cube-weighted and a squarefree square-weighted coordinate. The grading of the sign, however, is \((-1)^{\deg V}=(-1)^{\deg B}\) at \(q\equiv3\bmod4\), not an integer-size parity. Compare the [standard polynomial zeta and normalization](https://www.math.uchicago.edu/~farb/papers/Pn-FqT.pdf).

### Finite shell theorem, not just a limiting sign

On writing \(r=\deg B\), let \(w_{n,r}\) be the total normalized positive weight at deficiency degree \(r\). Set \(c_0=c_1=1\) and \(c_v=1-1/q\) for \(v\ge2\); these follow by comparing coefficients in the monic squarefree series \((1-qz^2)/(1-qz)\). For \(0\le r\le2n\),
\[
 w_{n,r}=q^{-r}\sum_{u=\max(0,r-n)}^{\lfloor r/2\rfloor}c_{r-2u}.
\]
The even-to-odd step does not increase the sum inside: the upper index is unchanged, the lower cannot fall, and \(c_{2j+1}=c_{2j}\). The odd-to-even step increases it by at most 1: the upper index gains one new term \(c_0\), the lower cannot fall, and each existing coefficient is no larger. Since the last odd term is \(c_1=1\), this second ratio is at most \(2/q<1\). Therefore the sequence is **strictly decreasing** for odd \(q\ge3\). For \(q\equiv3\bmod4\) every nonempty interval of shells has signed sum of the sign of its first shell, by pairing successive terms. In particular at **every** \(n\ge1\) the ordinary proper signed sum is negative (start at \(r=1\)), but dropping the degree-one shell as well restores positive sign (start at \(r=2\)). No asymptotic cutoff is needed. At \(q\equiv1\bmod4\) all signs are positive.

For fixed \(r\) the limiting shell is \(w_r=q^{-r}[1+(1-1/q)\lfloor r/2\rfloor]\). In particular \(w_{2j+1}=w_{2j}/q\). The contribution from each even shell and the following odd shell is positive. The only unmatched effect when proper divisors begin at shell one is the missing positive root. For \(q=3\) this produces the prior 65% negative proper weight, against 28.45% for the integers. The exact cutoff repair uses valuation **and** grade, not a universal change to the reciprocity sign.

## 3. The three edges and the matrix that names them

The old line/cycle/star trijection marks \(P_4\), \(C_3\sqcup K_1\), or \(K_{1,3}\) *inside* a tournament and changes its stabilizer. Here the four vertices are themselves **tilings**. On four vertices those are exactly the three simple types with three edges; complement exchanges the rooted star and the isolated parent plus sibling triangle, leaving the path type fixed. More generally any graph with \(v-1\) edges and \(c\) components has cycle rank \(c-1\) (remove a spanning forest of \(v-c\) edges). Counting \(v-1\) alone cannot tell whether the designated parent reaches any child. The rooted star and the sibling triangle plus isolated parent are the smallest instance.

Use the inherited reflexive shared-path square at order \(n\): fix the diagonal to 1 and the nearest directed comparisons forward, then store one tiling in the strict upper free entries and the other in the mirrored lower free entries (read both with the same reversal-bit convention). Each such binary matrix canonically names one **ordered pair of tilings**; transpose exchanges halves at the level of free entries, followed by restoring the prescribed spine. In a graph of tilings, use a *set* of these matrix labels as chosen edges. Its image in the ten nodes is naturally a multigraph, loops allowed: endpoint quotienting cannot be assumed to preserve connectivity tests or a selected incidence. This is not the archive's different consecutive-order square codec, which uses the diagonal for free data.

For an actual face of the six-chord cube, take masks \(16,17,18,19\) (little-endian reverse bits on \(02,03,04,13,14,24\)); their canonical merged labels are respectively \(8,66,81,72\). Make mask 19 the parent. The three matrix edges incident to 19 and the three sibling edges are disjoint, and survive as complementary three-edge sets on four different nodes. The three-edge path \(19,17,16,18\) uses just one-chord changes. A star or its complementary triangle requires one two-chord change on this fixed face. These are selected edges, not claims about the induced subgraph of the full native flip graph, which already contains the square.

Encode a parent in a two-bit slot by \(11\), and its children by \(01,00,10\). A length-\(d\) prefix occupies \(d\) successive slots; mark the remaining slots \(11\). Appending the next digit overwrites precisely one slot, and the inverse recovers the last assigned slot and resets it to \(11\). This embeds the entire depth-three tree in the 64 tilings with \(1+3+9+27=40\) marks and 39 selected matrix edges. The coincidence with the 40 reflection orbits of the native walk is not an identification. Exhausting slot pairings/orders and translations gives **at most 37** different reflection orbits on these 40 marks. Equality uses ordered pairs \((0,5),(1,4),(2,3)\) and XOR mask 3: it hits all 16 fixed tilings but repeats three two-element orbits. This is an exact distinction between a prefix hierarchy and stationary flip information.

## 4. One sidecar recovers both the sign and the full-divisor event

For the three-active-prime case, use slot pairs \((0,1),(2,4),(3,5)\) by bit position, XOR mask 6, and the 27 leaf words. Off-center states select just one bit in their slot. Choose mask **8** as the full-divisor corner, so its merged node **9** is a singleton within the chart. One may order the two outer choices independently per slot to make this the all-maximal corner. Only merged node **8** needs another bit, and that bit asks for the reciprocity sign (masks 11 and 2 positive, 10 and 3 negative). No other node needs an arithmetic mark to decide these two questions. This identifies the excluded atom and sign, not its numerical weight under a general assignment of prime sizes.

An exhaustive certificate is below: there are 1296 all-node chart/corner choices in the stated class, counted with their marks; none has zero ambiguous nodes for the joint query. Fourteen require just one ambiguous node with two possible answers. These are static observation claims; for a dynamical claim keep the extra edge labels or the native reflection refinement. In particular one cannot read the all-shell theorem from the ten unweighted names; it uses the measured mass on every grade.

### JavaScript replay (function body)

```js
const pair=(vs)=>vs.length?vs.slice(1).flatMap(v=>pair(vs.filter(x=>x!==vs[0]&&x!==v)).map(p=>[[vs[0],v],...p])):[[]];
const perm=(xs)=>xs.length?xs.flatMap((x,i)=>perm(xs.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const chords=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]],node=[];
for(let m=0;m<64;m++){const beats=(x,y)=>x<y?!(m&(1<<chords.findIndex(([a,b])=>a===x&&b===y))):!beats(y,x);let mn=1024;for(let pp of perm([0,1,2,3,4])){let c=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)c=2*c+Number(beats(pp[i],pp[j]));mn=Math.min(mn,c,1023-c)}node[m]=mn}
const hist={},w={},loc=new Set();const ekey=(a,b)=>Math.min(a,b)+":"+Math.max(a,b);for(let a=0;a<64;a++)for(let j=0;j<6;j++)if(node[a]!==node[a^(1<<j)])loc.add(ekey(node[a],node[a^(1<<j)]));
const faces={};
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let t=0;t<64;t++)if(!(t&(1<<i|1<<j))){let xs=[t,t^(1<<i),t^(1<<j),t^(1<<i)^(1<<j)],ys=xs.map(x=>node[x]);if(new Set(ys).size!==4)continue;let e=[];for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)if(loc.has(ekey(ys[a],ys[b])))e.push([a,b]);if(e.length!==3)continue;let d=ys.map((y,i)=>e.filter(v=>v.includes(i)).length).sort().join("");(faces[d]??=[]).push({xs,ys,e})}
for(let p of pair([0,1,2,3,4,5]))for(let t=0;t<64;t++){
let rows=[],table={};for(let a=0;a<27;a++){let d=[a%3,Math.floor(a/3)%3,Math.floor(a/9)],x=t,s=0,outer=true;for(let j=0;j<3;j++){if(d[j]===1){s^=1;outer=false}else x^=1<<p[j][d[j]/2]}rows.push([x,s,outer]);(table[node[x]]??=[]).push([x,s]);}
if(Object.keys(table).length!==10)continue;
for(let [top,,outer] of rows)if(outer){let qs=Object.entries(table).map(([n,y])=>[n,new Set(y.map(([x,s])=>2*s+Number(x===top))).size]).filter(x=>x[1]>1);let k=qs.length+":"+Math.max(1,...qs.map(x=>x[1]));hist[k]=(hist[k]??0)+1;if(!w[k])w[k]={p,t,top,qs,tab:table};}
}
const R=x=>((x&1)<<5)|((x&2)<<3)|(x&12)|((x&16)>>3)|((x&32)>>5);
let mx=0,hit=0;
for(const base of pair([0,1,2,3,4,5]))for(const p of perm(base))for(let t=0;t<64;t++){
 let xs=[];for(let d=0;d<=3;d++)for(let a=0;a<3**d;a++){
 let x=t,v=a;
 for(let j=0;j<3;j++){if(j>=d)x^=(1<<p[j][0])|(1<<p[j][1]);else{
 let c=v%3;v=Math.floor(v/3);if(c!==1)x^=1<<p[j][c/2]}}
 xs.push(x)
 }
 let k=new Set(xs.map(x=>Math.min(x,R(x)))).size;if(k>mx){mx=k;hit=1}else if(k===mx)hit++;
}
return {hist,witness:w["1:2"],mx,hit,face:[16,17,18,19].map(x=>node[x])};
```
