# 64, 20, 10: an optimal marked first-return cycle

**PROVED + FINITE-EXACT:** a single marked Gray cycle simultaneously carries the 64-phase radix-nine clock, an exact 20-phase first-return clock, and a Hamilton cycle on the ten merged order-five tournament nodes. The largest return gap is five, and five is optimal under the stated one-flip constraint. This is a common **marked schedule**, not an isomorphism of the quotient graphs or a factor of the uninterrupted 64-tick dynamics.

**Inheritance and sideways checks.** The [998001 carry clock](decimal_998001_radix9_gray_tournament_clock_20261209.md) supplies the 64 actual phases and the unordered 20-report observer. The [six-cycle probe chamber](rule30_metagraph_six_cycle_probe_chamber_20261209.md) keeps the three named two-bit groups. The [20–41–42 comparison](aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) supplies an actual order-20 finite return and the non-equivariance of the divisor-grid layout; see also [the aliquot 20/32 atlas](micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md) and the [fibre inverse, THM-781](../../01-canon/theorems/THM-781-hamiltonian-path-inverse-metagraph-fibre.md). The independently chosen checks below use symmetric tensors, a quotient obstruction, an optimal detour problem, and the ordered-vs-unordered loss from the [Pascal source/sink transport](grh_pascal_source_sink_no_escape_all_orders_20261209.md). The clocks do not imply a zeta bound.

## 1. Arithmetic rail: 20 follows from a period, 10 from its half-turn

\[
 \sigma(20)=(1+2+4)(1+5)=42,\qquad
 s(n)=\sigma(n)-n,\qquad 20\to22\to14\to10\to8\to7\to1\to0.
\]
So 10 genuinely appears in the aliquot orbit, at the third step; it is not the aliquot image of 20 itself. Independently, \(2^{10}=-1\bmod41\) and \(2^4\not\equiv1\bmod41\), so the order of 2 is exactly 20. (A divisor of 20 not dividing 10 would otherwise have to be 4.) The squares in \(\mathbb F_{41}^{\times}\) form this order-20 orbit. Its antipodal quotient \(u\sim-u\) has order 10, with \(u\mapsto u^2\) identifying it with the order-10 subgroup and transporting a doubling step to multiplication by 4. On the full projective line there is also the nonsquare 20-cycle, with 0 and \(\infty\) fixed: \(42=20+20+1+1\). This is a clock decomposition, not a statement that the underlying \(7\)-by-\(6\) divisor grid carries those arrows.

## 2. Two actual 10s, not one quotient

Encode a marked five-vertex tiling by the six reverse-chord flags in the order
\(13,14,15,24,25,35\); the forward Hamilton path is fixed. Use little-endian masks. Group consecutive bits into three digits \(d_1,d_2,d_3\in\{0,1,2,3\}\). A report is their sorted word, equivalently the digit-cube sum, which determines the multiset for these three digits. This is the \(S_3\) quotient with fibre sizes \(1,3,6\). Complement sorts \((3-d_1,3-d_2,3-d_3)\). There is no fixed report: a fixed multiset would have equal counts on each of the pairs \(\{0,3\}\) and \(\{1,2\}\), hence even size, contrary to three. Therefore the 20 reports have ten antipodal pairs.

The **actual merged metagraph** forgets a Hamilton-path marking through tournament isomorphism and converse. It does not identify a tiling with its literal six-bit complement: masks 0 and 63 belong to different merged nodes. We preserve single-tile moves on the marked cube, and take their image in the metagraph's **local-flip graph**, not in its blue/black complement-line channel. The simple report quotient after antipodal merging is bipartite: parity of the six-bit weight survives group permutations and complement, while every one-bit edge changes it. The actual local-flip graph has a triangle, exhibited below. Thus no graph isomorphism can identify these two ten-vertex quotients.

## 3. One marked atlas that reaches both: optimal gap five

The following half-cycle \(S\), in the hyperplane with bit of weight 16 equal to zero, makes **both** readings bijective at once. The class labels are the least ten-bit adjacency code over relabeling and converse (not the repository's displayed rank/address IDs).
    
| phase \(j\) | mask | digit report | merged class code | tick of the 64-cycle |
|---:|---:|:---:|---:|---:|
| 0 | 42 | 222 | 8 | 0 |
| 1 | 40 | 022 | 4 | 1 |
| 2 | 41 | 122 | 12 | 6 |
| 3 | 45 | 123 | 76 | 11 |
| 4 | 44 | 023 | 41 | 16 |
| 5 | 12 | 003 | 40 | 19 |
| 6 | 8 | 002 | 5 | 20 |
| 7 | 0 | 000 | 0 | 25 |
| 8 | 1 | 001 | 2 | 30 |
| 9 | 5 | 011 | 10 | 31 |

Append \(S\oplus63\) in the **same** order. Each transition flips one bit, including \(5\to21=42\oplus63\) and its antipodal join. The 20 distinct reports are all met once, with literal bit complement at phase \(+10\). The ten antipodal report pairs and the ten actual merged nodes are both met once on the chosen half. In fact the listed ten merged nodes form a Hamilton cycle in the local-flip graph: the nine internal edges are witnessed by the table; the closing \(10\to8\) is witnessed by the flip \(5\to4\). That last representative is not the starting mask 42. Nor can the last selected mask be adjacent to both the first selected mask and its antipode: they are distance six. The switch of representative is logically necessary for this simultaneous closure. The complementary half need not hit the ten merged nodes once, and in this witness does not.

There is a 64-cycle on the *same cube*, obtained by replacing the first nine arcs by the paths below and antipodally mirroring the choices. They cover exactly the hyperplane in the first half; the two joins are unchanged.
    
\[
\begin{array}{l}
42,40\\
40,32,34,35,33,41\\
41,43,47,15,13,45\\
45,37,39,38,36,44\\
44,46,14,12\\
12,8\\
8,9,11,10,2,0\\
0,4,6,7,3,1\\
1,5 .
\end{array}
\]
The first-return map on the 20 marked masks is exactly the short cycle, with gaps \(1,5,5,5,3,1,5,5,1,1\) repeated on the antipodal half. If the selected phases are adjacent in the cube's one-flip graph, every return gap of any full Gray clock preserving their cyclic order is odd by parity. The 20 gaps sum to 64. If all gaps were at most three their sum would be at most 60, proving optimality of the maximum gap five.

Initialize the two-digit radix-nine decoder at remainder 1 and assign tick \(i\) to the \(i\)th vertex of this full cycle. Assign arithmetic phase \(2^j\bmod41\) to the \(j\)th vertex of the short cycle. Then the three genuine half-turns agree on selected masks:
\[
 \text{radix-nine }+32
   \quad\longleftrightarrow\quad \text{flip all six bits}
   \quad\longleftrightarrow\quad
 \text{finite-field }u\mapsto-u.
\]
The halftime quotient on the selected rail is multiplication by 4 on the squares of the selected field orbit. The base-nine assignment fixes origins but is not unique.

A **first-return** mark is necessary. A deterministic quotient of a transitive 64-cycle must itself be one cycle of length dividing 64: taking iterates of the image of the initial phase proves both assertions. Neither 20 nor 10 divides 64. No sorting, nonlinear relabeling of states, or forgetting the variable wait can make the reported values themselves such a factor. The actual carry plus a fixed marked return set achieves the stronger usable substitute. More widely, for \(m\) ordered two-bit groups a complete multiset report has \(\binom{m+3}{3}\) values. For \(m\ge2\) this is never a power of two: if \(m\) is odd its middle odd factor \(m+2>3\) cannot be canceled by the only odd denominator factor 3; if \(m\) is even the two odd factors \(m+1,m+3\) have product greater than 3. Thus this factor obstruction is not special to 64. This general statement uses the multiset itself; the three-digit cube-sum decoding is not assumed in larger alphabets of multisets.

## 4. Independent spectral check: which perspective dimensions survive?

Consider uniform one-bit flips on \(Q_6=Q_2^{\square3}\), not the deterministic Gray clock. The cube adjacency operator restricts to the functions invariant under permuting the three factors, which is exactly the weighted transition on the 20 reports (divide adjacency by six for transition probabilities). A change from digit \(i\) to a neighboring digit \(j\) has multiplicity equal to the number of copies of \(i\); stationary weights are the original fibre sizes divided by 64, not uniform over 20. The four single-factor Walsh eigenvectors have eigenvalues \(2,0,0,-2\). Summing their eigenvalues over unordered triples proves that the report operator has eigenvalues \(6-2k\) with multiplicities
\[
                (1,2,4,6,4,2,1),\qquad k=0,\ldots,6.
\]
Explicitly a monomial in the symmetric cube of the four factor modes has total Walsh degree \(k\) when its four occupations sum to three and their dot product with \((0,1,1,2)\) is \(k\). Complement acts by \((-1)^k\). Its even sector has \(1+4+4+1=10\) dimensions; the odd sector also has ten. So the same ten antipodal report pairs can be obtained by a linear projection of the **weighted** operator, retaining even modes. This is not a calculation on the canonical tournament class graph: for example, actual merged codes \(0,2,4\) form a local triangle via the witness flips \(0\to1\), \(1\to3\), and \(0\to2\). The report graph after antipodal merging has 17 simple edges and is bipartite. Even a shared Hamilton schedule does not preserve these remaining edges, the measures, or the spectrum.

**Next step.** The optimum is one common bottleneck bound, not a classification of optimal clocks. Try optimizing a second, signed port observable on the unused detours (e.g. blue versus black complement endpoints) while keeping both ten-point transversals. The graph result supplies a model of how an explicit sidecar can restore an operation lost under scalar compression, and an exact adversary against pretending that the sidecar was unnecessary.


## 5. A second optimum: exactly five blue representatives at most

The displayed section also maximizes the number of **blue complement lines** it selects, in the following explicitly finite model. Partition the six raw tiling bits arbitrarily into three pairs, choose low/high within each pair (up to simultaneously exchanging low/high in all three), and keep the three pair-digits without bit offsets. Range over directed antipodal 20-cycles of physical flips that visit each report exactly once. Count each length-ten consecutive section whose actual merged nodes occur once each. A selected mask is blue iff positional path reflection fixes it, i.e. bit 1 equals bit 6 and bit 2 equals bit 5.

Among 60 marked pair charts, the exact replay finds 69,120 directed report cycles normalized at mask 0, and 384 eligible half-circle sections, with direction and chart retained. Of these, 132 also close to a Hamilton cycle in the local metagraph. A section selects **at most five** blue lines, even without requiring metagraph closure or extension to a 64-cycle. The distribution across all 384 sections is 128 with three blue lines, 180 with four, and 76 with five. Of the 24 sections that both close in the metagraph and lie in a fixed coordinate hyperplane, 20 select five blue lines. The first-return clock above attains this second maximum *and* the minimum largest gap five. No claim on digit charts with independently complemented input coordinates is made.

Completeness of the enumeration is small and explicit. A section covering the actual nodes must contain mask 0, because the transitive node has that one marked tiling. Start each oriented short cycle at mask 0, extend by one-bit flips without repeating an antipodal report pair for the first ten distinct states, check the join to 63, and append the complementary half. Then test precisely the ten cyclic half-circle starting positions whose windows contain 0. There are 15 raw-bit matchings and four independent orientation choices after the common swap. The simultaneous low/high swap just exchanges digit symbols 1 and 2 throughout and therefore changes no report fibres. This tracks symmetry and coverage separately, as in the earlier signed-line atlases. The code below replays the optimum rather than guessing it from the apparent density \(8/32\) of blue lines.

## Exact replay

~~~js
const R=n=>Array.from({length:n},(_,i)=>i), wt=x=>x.toString(2).replace(/0/g,"").length;
const report=w=>R(3).map(i=>(w>>(2*i))&3).sort((a,b)=>a-b).join("");
const reports=[...new Set(R(64).map(report))].sort();
const comp=s=>[...s].reverse().map(x=>3-Number(x)).join("");
const can=s=>[s,comp(s)].sort()[0];
const graph=new Map(reports.map(s=>[s,new Set()]));
for(let w=0;w<64;w++)for(let i=0;i<6;i++)graph.get(report(w)).add(report(w^(1<<i)));
const q=[...new Set(reports.map(can))].sort(), qg=new Map(q.map(s=>[s,new Set()]));
for(const [s,A] of graph)for(const t of A)qg.get(can(s)).add(can(t));

const perm=(A)=>A.length===0?[[]]:A.flatMap(i=>perm(A.filter(j=>j!==i)).map(P=>[i,...P]));
const pairs=R(5).flatMap(i=>R(5).slice(i+1).map(j=>[i,j])), free=pairs.filter(([i,j])=>j>i+1);
function key(w,mirror=false){
 const M=R(5).map(()=>R(5).map(()=>0));
 for(let i=0;i<4;i++)M[i][i+1]=1;
 for(let k=0;k<6;k++){const [i,j]=free[k];M[i][j]=(w>>k&1)^1;}
 for(const [i,j] of pairs)M[j][i]=M[i][j]^1;
 let m=1024;
 for(const P of perm(R(5))){
  let a=pairs.reduce((a,[i,j],k)=>a+(M[P[i]][P[j]]<<k),0);
  m=Math.min(m,a,mirror?a^1023:1024);
 }
 return m;
}
const T=R(64).map(w=>key(w,true)), tc=[...new Set(T)].sort((a,b)=>a-b);
const tg=new Map(tc.map(t=>[t,new Set()]));
const lg=new Map(tc.map(t=>[t,new Set()]));
const nF=tc.map(t=>T.filter(x=>x===t).length);
for(let w=0;w<64;w++){for(let i=0;i<6;i++){const t=T[w^(1<<i)];if(t!==T[w])tg.get(T[w]).add(t)}lg.get(T[w]).add(T[w^63]);}

const A=[[42,40],[40,32,34,35,33,41],[41,43,47,15,13,45],[45,37,39,38,36,44],[44,46,14,12],[12,8],[8,9,11,10,2,0],[0,4,6,7,3,1],[1,5]];
const S=A.map(a=>a[0]).concat(A.at(-1).at(-1));
const U=A.flatMap(a=>a.slice(0,-1)).concat(A.at(-1).at(-1));
const turn=L=>L.concat(L.map(x=>x^63)), C20=turn(S), C64=turn(U);
const assert=(b,m)=>{if(!b)throw Error(m);};
function cycle(L){return new Set(L).size===L.length&&L.every((w,j)=>wt(w^L[(j+1)%L.length])===1);}
assert(C20.length===20&&C64.length===64&&cycle(C20)&&cycle(C64),"physical cycles");
assert(new Set(C20.map(report)).size===20,"all report phases");
assert(new Set(S.map(w=>can(report(w)))).size===10,"antipodal reports");
assert(new Set(S.map(w=>T[w])).size===10,"ten actual merged nodes");
assert(S.every((w,j)=>tg.get(T[w]).has(T[S[(j+1)%S.length]])),"ten-cycle on merged local graph");
assert(T[5]===10&&T[4]===8&&wt(5^4)===1,"closing representative");
const marks=C64.map((w,j)=>C20.includes(w)?j:-1).filter(j=>j>=0);
assert(marks.map(j=>C64[j]).join()===C20.join(),"first-return order");
const gaps=marks.map((m,j)=>(marks[(j+1)%20]-m+64)%64);
assert(Math.max(...gaps)===5&&gaps.slice(0,10).join()==="1,5,5,5,3,1,5,5,1,1","optimal dilation gaps");
assert([...qg.values()].reduce((s,a)=>s+a.size,0)===34,"seventeen edges");
assert(T[0]!==T[63]&&tg.get(0).has(2)&&tg.get(2).has(4)&&tg.get(4).has(0),"actual quotient obstruction");
const deg=Array(41).fill(0);let x=1;
for(let j=0;j<20;j++){assert(!deg[x],"distinct clock phases");deg[x]=1;if(j===10)assert(x===40,"half turn");x=(2*x)%41;}
assert(x===1,"clock return");
const blue=w=>((w&1)===((w>>5)&1)&&((w>>1)&1)===((w>>4)&1));
const ps=S=>!S.length?[[]]:S.slice(1).flatMap(i=>ps(S.slice(1).filter(j=>j!==i)).map(M=>[[S[0],i],...M]));
const stats={};let best=0, sol=null, cl=0;
for(const M0 of ps(R(6)))for(let orientation=0;orientation<4;orientation++){
 const M=M0.map((M,i)=>i&&orientation>>(i-1)&1?[M[1],M[0]]:M);
 const rp=w=>M.map(([i,j])=>((w>>i)&1)+2*((w>>j)&1)).sort((a,b)=>a-b).join(""), r=R(64).map(w=>can(rp(w)));
 function go(P,s){
  if(P.length===10){
   if(wt(P.at(-1)^63)!==1)return;
   cl++;const C=P.concat(P.map(x=>x^63));
   for(const j of [0,...R(9).map(i=>i+11)]){
    const H=R(10).map(k=>C[(j+k)%20]), t=H.map(w=>T[w]);
    if(new Set(t).size!==10)continue;
    const cycles=t.every((w,k)=>tg.get(w).has(t[(k+1)%10]));
    const axis=R(6).find(i=>H.every(w=>((w^H[0])>>i&1)===0));
    const nb=H.filter(blue).length,key=[nb,cycles,axis!==undefined].join(":");
    stats[key]=(stats[key]??0)+1;if(nb>best){best=nb;sol=[M,H,axis,cycles];}
   }
   return;
  }
  for(let i=0;i<6;i++){const w=P.at(-1)^(1<<i);if(!s.has(r[w]))go([...P,w],new Set([...s,r[w]]))}
 }
 go([0],new Set(["000"]));
}
const hist=k=>Object.entries(stats).filter(([s])=>s.startsWith(k+":")).reduce((a,[,v])=>a+v,0);
const closed=Object.entries(stats).filter(([s])=>s.split(":")[1]==="true").reduce((a,[,v])=>a+v,0);
assert(cl===69120&&[3,4,5].map(hist).join()==="128,180,76"&&Object.values(stats).reduce((a,b)=>a+b,0)===384,"exhaustive blue counts");
assert(closed===132&&best===5&&stats["5:true:true"]===20&&stats["4:true:true"]===4,"signed-port optimum");
console.log("64/20 joint cycle, gap-five optimum, and complete blue-port census verified");
~~~
