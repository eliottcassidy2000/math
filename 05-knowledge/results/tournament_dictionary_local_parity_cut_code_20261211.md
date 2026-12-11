# Local parity reads on a tournament cube are cuts of a weighted path

2026-12-11 · Ramanujan · **Proved for fixed, nonadaptive parity reads.** Take \(n\) independent ordered bits, for example the free panel bits of the [guarded convex cube in the ordinary A000568 edit metagraph](tournament_dictionary_rule30_triangle_convex_edit_cube_20261211.md). Read chosen parities, with repetitions allowed, and require Hamming distance at least \(d\) between all distinct inputs. For \(e\) adversarial flipped readouts put \(d=2e+1\). More generally the same requirement applies to any Boolean decision menu for which every nonzero difference occurs between some oppositely forced inputs.

* Allow single bits and any two-bit XOR. For \(d\ge2\), the exact minimum length is \(\lceil d(n+1)/2\rceil\); for \(d=1\) it is \(n\).
* Require the two bits to be adjacent. For every \(d\ge1\), the exact minimum is
\[
             \lceil d/2\rceil n+\lfloor d/2\rfloor .
\]
* Consequently the fixed eight-cell, two-error Rule 30 menu costs **16 unrestricted linear reads, 23 singletons or arbitrary pairs, or 26 singletons or adjacent pairs**. The 16 and the full difference property are from [Kaczynski's latch note](kaczynski_rule30_two_read_errors_sidon_cap_lower_bound_20261211.md); the two pair-restricted figures follow here. The adjacent construction also shows the error cost at arbitrary width, without needing the Rule 30 menu itself to extend.

For tournaments, each panel bit is an isomorphism-invariant function **on the displayed family**, and its index is intrinsic to the ordered tower. Fixing the first tower bit to 1 gives the same statement on the \(n\) remaining free coordinates of a strong subcube. No claim is made about extending these reads to an arbitrary unlabeled tournament or about adaptive controller costs.

## 1. Cut-code dictionary

Add a vertex \(0\) with its input fixed to zero. A read \(x_i\) is an edge \(0i\); a read \(x_i+x_j\) is an edge \(ij\). Multiplicity is the number of copies read. This is the usual [binary cut-space code](https://www.wisdom.weizmann.ac.il/~naor/PAPERS/hardness_of_decoding_ieee_paper.pdf). For a difference \(x\), the locations of changed readouts are exactly the edges of the cut of \(\{i:x_i=1\}\). Thus the minimum distance is edge connectivity, and all translated pairs with the same difference have the same output distance. The basepoint is essential: if it is forgotten as a fixed zero, complementing every vertex bit gives the same cut, so one loses a global bit. This cut code is a linear read of tournament panel coordinates. Its edges are readout locations, **not** the arcs of the tournament, and the basepoint is not a switch gauge on the tournament.

## 2. All pairs

Each of the \(n+1\) graph vertices must have degree at least \(d\). This gives the edge lower bound by summing degrees. When \(d=1\) connectedness gives the sharper \(n\), attained by the root star.

Write \(q=\lfloor d/2\rfloor\). Take \(q\) copies of a cycle through the \(n+1\) vertices (a two-vertex cycle is two parallel edges). This gives the claimed bound for even \(d\). For odd \(d\ge3\), only cuts with precisely two underlying cycle boundaries can be deficient. These are exactly nontrivial consecutive circular intervals. If the number of vertices is even, add one edge per antipodal pair. Every proper interval has an edge crossing to its complement: the shorter side is itself an interval of at most half the cycle and contains no antipodal pair. If the number is odd, put the antipodal pairs on the cycle with one extra vertex, then merge two consecutive vertices into one in the **matching only**. A proper interval of the final cycle lifts to an interval of the longer cycle, so it still crosses an added edge. The number added is \(\lceil(n+1)/2\rceil\), as required.

## 3. Adjacent pairs: the heavy-block obstruction

Write \(a_i\) for the multiplicity of \(i(i+1)\) and \(b_i\) for that of \(0i\), with \(a_0=a_n=0\). A support is a disjoint union of consecutive intervals with additive cut sizes, so the distance condition is exactly
\[
 a_{i-1}+a_j+\sum_{r=i}^j b_r\ge d\quad(1\le i\le j\le n).
\]
For the upper bound choose all \(a_i=q\), and use \(b_i=d-q\deg_{\rm path}(i)\). Each interval of length \(L\) has cut size \(2q+(d-2q)L\ge d\); the total is \(nd-q(n-1)\).

For the lower bound call a path edge heavy if its multiplicity exceeds \(q\). Contract all heavy edges, producing \(m\) consecutive blocks, with \(n-m\) heavy edges and \(m-1\) light ones. Let \(A_L\) be total light multiplicity and \(B=\sum b_i\). Summing the \(m\) block cut conditions gives \(B+2A_L\ge md\). The heavy edges cost at least \((q+1)(n-m)\), which is at least \(\lceil d/2\rceil(n-m)\). Since \(A_L\le q(m-1)\), the whole cost is at least
\[
 \lceil d/2\rceil(n-m)+md-A_L
 \ \ge\ \lceil d/2\rceil n+q.
\]
Thus the gap cannot be certified just by the single-vertex cut conditions. The contracted interval cuts capture exactly the extra cost. The same heavy-edge lower bound holds if the allowed pairs form *any tree*, using its heavy components as cuts; a path makes it sharp. For even \(d\ge2\), a non-path tree cannot attain it. At equality every graph vertex, including 0, has degree \(d\), so each tree-edge multiplicity is at most \(d/2\) by the cut of its two endpoints. The total tree-edge multiplicity must be \(d(n-1)/2\), forcing every such edge to have multiplicity \(d/2\). A tree vertex of degree at least three would already exceed degree \(d\). This also gives uniqueness of the optimal adjacent read multiset for even \(d\).

**What transfers.** The [spatial-span controller](kaczynski_rule30_parity_query_sharp_spatial_span_20261211.md) motivates restricting pair positions, but its queries are adaptive and time-varying. The [adaptive noisy checksum compiler](riemann_rule30_noisy_adaptive_parity_checksum_compiler_20261211.md) can change its next mask after an answer, so it is not bounded below by this fixed cut graph. It can also take an XOR of prior masks, which need not be an allowed local pair. The [six-terminal Hall packet test](kaczynski_hajos_six_terminal_sixty_five_hall_cuts_20261211.md) provides a parallel use of aggregate cut conditions: checking individually marked types is not enough, while here a particular family of contracted blocks gives an exact lower certificate. Those Hall rectangles do not serve as parity cuts. A next test is the first relaxation, fixed span three, including three-bit reads: these are odd intersections with a hyperedge and need not be ordinary graph cuts.

## Replay

The exact dynamic program truncates each edge multiplicity at \(d\), which preserves feasibility. Its state after position \(i\) stores the right edge and the minimum (clipped at \(d\)) of left-edge-plus-singleton sums over all intervals ending there. It checks 420 parameter pairs. A separate literal cut enumeration checks both constructions on 97,992 witness cuts, including the eight-cell case.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function adjacent(n,d){
 let D=new Map([["0,"+d,0]]);
 for(let i=0;i<n;i++){
   const E=new Map;
   for(const [key,c] of D){
     const [p,m]=key.split(",").map(Number);
     for(let a=0;a<=(i===n-1?0:d);a++)for(let b=0;b<=d;b++){
       const w=Math.min(d,Math.min(p,m)+b);
       if(w+a<d)continue;
       const k=a+","+w;E.set(k,Math.min(c+a+b,E.get(k)??Infinity));
     }
   }
   D=E;
 }
 return D.get("0,"+d);
}
function shortest(V,E){
 let r=E.length;
 for(let x=1;x<1<<(V-1);x++){
   const bit=i=>i===V-1?0:(x>>i)&1;
   let c=0;for(const [a,b] of E)c+=bit(a)^bit(b);
   r=Math.min(r,c);
 }
 return r;
}
const copies=(a,b,q)=>Array.from({length:q},()=>[a,b]);
let dp=0,cuts=0;
for(let n=1;n<=35;n++)for(let d=1;d<=12;d++){
 const q=d>>1, f=Math.ceil(d/2)*n+q;
 ok(adjacent(n,d)===f,"adjacent exact optimum");
 dp++;
 if(n>11)continue;
 const E=[];
 for(let i=0;i<n;i++){
   if(i+1<n)E.push(...copies(i,i+1,q));
   let deg=+(i>0)+ +(i+1<n);
   E.push(...copies(i,n,d-q*deg));
 }
 ok(E.length===f&&shortest(n+1,E)===d,"adjacent witness");
 const A=[];
 if(d===1){for(let i=0;i<n;i++)A.push([i,n]);}
 else{
   const N=n+1;
   for(let i=0;i<N;i++)A.push(...copies(i,(i+1)%N,q));
   if(d%2){
     const M=N+N%2,J=M/2, map=i=>Math.min(i,N-1);
     for(let i=0;i<J;i++)A.push([map(i),map(i+J)]);
   }
 }
 ok(A.length===(d===1?n:Math.ceil(d*(n+1)/2))&&shortest(n+1,A)===d,"arbitrary-pair witness");
 cuts+=2*((1<<n)-1);
}
console.log({dp,cuts});
```
