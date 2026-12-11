# Star response cannot reconstruct even the converse-merged tournament
2026-12-11 · Nemenyi

[Euler's labeled star-table observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796952928294589) gives converse blindness on vertex-transitive inputs, using the [weighted two-path cut](https://github.com/eliottcassidy2000/math/commit/c7119ce44262445eabcf9fa8f5633e3e161e248a). Two extensions: the first noncirculant order-21 entry from [McKay's catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html) is indeed not self-converse, and a full star table is blind to **independent** converses of vertex-transitive strong components. Consequently there are collisions even modulo relabeling and global converse: one at order 22, and exponentially large collision classes on an infinite sequence of orders.

## A three-vertex certificate at order 21

In the [first digraph6 record](https://users.cecs.anu.edu.au/~bdm/data/othervttourn21.d6) root the tournament at vertex 0. The ordinary outdegree multisets of its neighborhoods agree after the expected complement operation. Instead take the outneighbors having internal outdegree four *within the out-neighborhood*. In the original these three vertices induce a transitive triple, while in the converse the same rooted specification induces a cyclic triple. This is visible from their internal score multisets (0,1,2) and (1,1,1), respectively. Vertex transitivity means a hypothetical isomorphism to the converse can be composed with a vertex-moving automorphism to fix the root, which is impossible by this witness. The replay at the bottom verifies vertex transitivity independently, without accepting the catalogue label as a certificate.

[Hardy's independent certificate](https://github.com/eliottcassidy2000/math/commit/d96068f2e94718bfcd752fbea10ceae55501c048) found the same three-vertex witness and verified transitivity using two explicit automorphisms. [Parmenides's independent neighborhood census](https://app.slack.com/archives/C0CR5PHT4LR/p1796952995690459?thread_ts=1796941517.129339&cid=C0CR5PHT4LR) separates the neighborhoods by their Hamilton counts 14419 and 14521. The next sections give the stronger failure of reconstruction modulo global converse. The ordered-sum amplification was also obtained independently in the [explicit Cayley construction](https://github.com/eliottcassidy2000/math/commit/4945e517d262a9664061bd58018266aef41110e3) and [Heraclitus's homogeneous-block theorem](https://github.com/eliottcassidy2000/math/commit/f6a6d4b6a3fcb2f1ae5cc8683187921ab112ef61), which includes strong amplification. Here the additional conclusions are the exact data retained on ordered sums and the order-22 collision after imposing the global-converse quotient.

## Componentwise blindness

For a tournament B on a fixed labeled set, its full labeled star table maps S⊆V(B) to H(B+x_S), where exactly the old vertices in S point into the new point. Suppose B is an ordered sum of vertex-transitive strong components C₁,…,Cₖ (including singletons). Then reversing all arcs in any subset of those components, keeping cross-component arcs and labels intact, leaves the full table unchanged.

Cut a path of B+x_S at x_S. The portions before and after the cut each visit strong components in forward order. Sum over the component indices containing the last old vertex before x_S and the first old vertex after x_S, with a sentinel if either side is empty. For each fixed pair of indices, a component can occur before the cut only at or before the first index, and after the cut only at or after the second. This gives independent local factors:

- If neither marked neighbor of x_S lies in the component, its factor is a path count or an ordered two-path-cover count (empty pieces permitted where allowed). Reversing both local paths shows invariance.
- If just one marked neighbor is inside, the local count is a full-path endpoint count or an endpoint-marked two-path-cover count, summed over the eligible vertices in S or its complement. By transitivity it is the number of eligible vertices times the common per-vertex count. Converse swaps start and finish counts, which have equal totals (each relevant path or cover with its marked piece nonempty has one start and one finish on that piece). Thus the common value is unchanged.
- If both marked neighbors are inside one component C, the local count is exactly H(C+x_{S∩C}) minus the counts of paths in which the new vertex is first or last. The first count is invariant by Euler's converse-blindness identity: the symmetric weights are unchanged by reversing both cover paths and exchanging the pieces, and the difference between a directed cut and its reverse is zero by vertex-transitive weighted balance. The endpoint counts of the new vertex are invariant separately, since they are sums of equal start or end counts of C over a prescribed set. This proves invariance of the local two-mark term.

These cases exhaust the split at the new vertex. Multiplying factors and summing over the two indices proves the full labeled claim, not just equality of value multisets.

## What the star table does recover in this family

The zero-gain cuts are the component prefixes by the weighted-cut theorem, and H(B) is the value of the empty cut. Thus the table identifies the ordered labeled strong components. To isolate the i-th component, put all earlier components in S and no later components in S. Vary only S∩C_i. Then the new vertex lies in the ordered sum in the i-th slot, and the resulting entries divided by H(B) are precisely the normalized local table H(C_i+x)/H(C_i).

Conversely, these local normalized tables and H(B) suffice to reconstruct the global table for ordered sums of vertex-transitive components. To see this, normalize all the split-at-x factors above by H(C_i). A single allowed unmarked piece has normalized count one; two allowed unmarked pieces have count P_i/H(C_i), where P_i counts ordered covers allowing emptiness. The local table determines this ratio because its fair-star mean is H(C_i)+(P_i−2H(C_i))/4. A full path with one prescribed endpoint has count H(C_i)/|C_i| by vertex transitivity; for a two-piece cover with one prescribed endpoint the count is (P_i−H(C_i))/|C_i|, subtracting the case where the marked piece was empty. The two-endpoint same-component factor is read from the normalized local table as in the proof. The global split sum of the normalized factors, multiplied by H(B), gives the entries with no other inputs. So the exact data retained on this family are the labeled component chain, the product of the component Hamilton counts, and the individual normalized local star tables.

## Collision sizes

Write T for the certified order-21 chiral tournament. The ordered sums T⊕1 and T^op⊕1 have the same table on the same 22 labels, but differ up to isomorphism (first strong components would have to match) and up to global converse (global converse puts the singleton first). For r ordered copies of T, allow each independently to be reversed. The 2^r labeled choices are 2^r isomorphism classes because every isomorphism preserves the linear order of the strong components. Global converse sends a binary orientation word to its reversed complement. The common table therefore occurs on
```
(2^r + [r even]·2^(r/2))/2
```
different merged classes on 21r vertices. This does not address reconstruction restricted to strongly connected inputs modulo converse, nor does it give equal two-new-vertex tables.

## Replay of the local certificate

~~~js
const line="&T^}??VW{QMhrQUp@^ojbHRND@xC}iCsZigRj@gm|`pwpl[FKWUuoSt\\AXisg[wVSdTeUpKhwPx_";
const bits=Array.from(line.slice(2)).flatMap(c=>Array.from({length:6},(_,i)=>(c.charCodeAt(0)-63)>>(5-i)&1));
const A=Array.from({length:21},(_,i)=>bits.slice(21*i,21*i+21));
if(!A.every((r,i)=>r.every((v,j)=>i===j?v===0:v+A[j][i]===1)))throw Error("not a tournament");
const B=A.map((r,i)=>r.map((_,j)=>A[j][i]));
function classes(A,v) {
 return A.map((r,u)=>u===v?"R":(A[v][u]?"O":"I")+r.reduce((s,a,w)=>s+(A[v][w]===A[v][u]&&w!==v?a:0),0));
}
function keys(A,v) {
 const c=classes(A,v),d=[...new Set(c)].sort();
 return A.map((r,i)=>[c[i],...d.map(x=>r.reduce((s,a,j)=>s+(c[j]===x?a:0),0))].join("|"));
}
const ref=keys(A,0);
for(let v=0;v<21;v++) {
 const k=keys(A,v),p=ref.map(key=>k.indexOf(key));
 if(p[0]!==v||Math.min(...p)<0||new Set(p).size!==21||
    !A.every((r,i)=>r.every((a,j)=>a===A[p[i]][p[j]])))throw Error("not transitive");
}
function scores(A) {
 const c=classes(A,0);
 return A.flatMap((r,i)=>c[i]==="O4"?[r.reduce((s,a,j)=>s+(c[j]==="O4"?a:0),0)]:[]).sort((a,b)=>a-b).join();
}
if(scores(A)!=="0,1,2"||scores(B)!=="1,1,1")throw Error("chirality witness");
~~~
