# One-apex path counts do not identify a spine, even up to isomorphism

2026-12-10. The [shared-apex cut formula](https://github.com/eliottcassidy2000/math/commit/32acb685b80983bacfe0afbaae02572e47f119a1) and [pointed circulation obstruction](https://github.com/eliottcassidy2000/math/commit/1351fc23f4cedf4149bc388c85ddb19b8fc993f4) suggest asking whether the loss of direction could disappear once one allows relabeling of the spine. It does not: there are **nonisomorphic 21-vertex tournaments** whose counts agree for every one-apex attachment on the same labeled vertex set. Such a pair exists at every order at least 21. This is an obstruction to a readout, not a restriction on possible absolute Chan–Pak path totals.

## Converse twins from transitivity

For a tournament \(T\) let \(H_T(S)\) be the Hamilton path count after adding an apex beating precisely \(S\subseteq V\). Let \(C_{ij}\) count two nonempty ordered paths covering \(V\), with the first ending at \(i\) and the second starting at \(j\). Set \(K_{ij}=C_{ij}+C_{ji}\) for \(i\ne j\). Then
\[
 H_T(S)=H(T)+\sum_{i\in S,\ j\notin S,\ i\to j} K_{ij}.
\]
Indeed every spine path admits one plus its number of \(S\)-to-complement transitions as insertion positions, by telescoping the endpoint indicators. The excess insertion terms across \(i\to j\) count \(C_{ij}\). Apex paths whose deletion is not a spine path are exactly \(C_{ji}\) over those same edges, since the deleted join \(j\to i\) is absent.

Path reversal preserves \(H(T)\) and \(K\) on passing to the converse \(T^{\mathrm{op}}\). Thus, simply cancelling internal edges,
\[
 H_T(S)-H_{T^{\mathrm{op}}}(S)
 =\sum_{i\in S}\left(\sum_{j:i\to j}K_{ij}-\sum_{j:j\to i}K_{ij}\right).
\]
In particular equality for all \(S\) holds if and only if these weighted imbalances vanish, and singletons detect any failure. In a vertex-transitive tournament all weighted out-sums are constant and all weighted in-sums are constant, since \(K\) is invariant under automorphisms. The totals of the two kinds of sum are equal, proving pointwise equality with the converse. Ordinary regularity alone is not used to infer weighted balance.

## An explicit nonisomorphic pair

Use \(G=C_7\rtimes C_3\), with \((a,b)(c,d)=(a+2^b c,b+d)\) over the respective moduli. Label \((a,b)\) by \(a+7b\). In the Cayley tournament take edges \(x\to y\) iff \(x^{-1}y\in D\), where
\[
 D=\{1,2,3,8,9,10,11,12,13,14\}.
\]
This is a tournament because \(D\) picks exactly one from each inverse pair. Left multiplication makes it vertex transitive.

To show the converse is nonisomorphic, it suffices to compare the out-neighborhoods at the identity in the two tournaments: an isomorphism could be translated to fix the identity. In each of these two ten-vertex subtournaments, record for every vertex its internal outdegree together with the sorted internal outdegrees of its out-neighbors. In the first, the degree-three vertex signatures have neighbor degrees \((3,4,5)\) and \((5,6,7)\). In the converse they have \((3,4,4)\) and \((5,6,7)\). This small local certificate suffices even though the degree multisets of the two neighborhoods agree.

## All larger orders, and vertex-transitive extensions

Prepend a transitive chain of any length, with all its vertices beating the core. The two padded boards still have the same cut weights and weighted out-scores. For endpoints both in the core, in a cover counted by \(C_{ij}\) the whole chain must precede the first path, because the second starts in the core. Thus the core \(K\)'s are unchanged. For endpoints both in the chain, the first path contains no core vertex, and the factor from the second path is \(H(T)\), the same after reversal. For a chain vertex \(y\) and a core vertex \(x\), the two possible marked orders use just two core factors: \(C_{yx}\) uses the number of whole-core paths starting at \(x\), and \(C_{xy}\) uses \(\sum_{A\ni x} \#\{\text{paths on }A\text{ ending at }x\}\,H(T-A)\), with \(H(\varnothing)=1\). The chain factors separate in each case. These core readings are both constant over \(x\) by transitivity, and their sums over \(x\) are reversal-invariant (count whole paths or ordered path covers, respectively). Hence each is unchanged upon reversing the core. All cross weights and arc directions agree; inside the core weighted balance finishes the score comparison. A vertex-transitive tournament is strongly connected since its strong components are linearly ordered and automorphisms fix their order. Thus the core remains the unique large strong component of either padded board and the two boards are still nonisomorphic.

For any odd \(m\ge1\), replace each Cayley vertex by the vertex-transitive cyclic tournament of order \(m\): its vertices are residues and an edge points to an increment in \(1,\ldots,(m-1)/2\). Orient edges between blocks uniformly by the Cayley tournament. The resulting lexicographic product is vertex transitive: translations in the base and independent cyclic translations in each block suffice. It therefore still has the same labeled one-apex counts as its converse.

Each block can be read from the tournament without labels. A pair within one block differs in its relation to at most \(m-2\) other vertices. A pair in distinct blocks has at least \(m\) distinguishing vertices: the two base vertices must differ in their relation to some third base vertex, since otherwise their base outdegrees would differ by one, contradicting regularity. All \(m\) vertices of that third block distinguish them. The same test works in the converse (for \(m=1\) use the original example). Any isomorphism to the converse would thus descend to an isomorphism of the base with its converse, impossible. This yields a pair at every order \(21m\) for odd \(m\).

## Replay of the local certificate

~~~js
const n=21,V=Array.from({length:n},(_,x)=>x),D=new Set([1,2,3,8,9,10,11,12,13,14]);
const mult=(x,y)=>(x%7+[1,2,4][Math.floor(x/7)]*(y%7))%7
                  +7*((Math.floor(x/7)+Math.floor(y/7))%3);
const inv=V.map(x=>V.find(y=>mult(x,y)===0));
for(const x of V.slice(1)) if(D.has(x)===D.has(inv[x])) throw Error("inverse pair");
const A=(x,y)=>D.has(mult(inv[x],y));
function triples(edge){
 const N=V.filter(x=>edge(0,x));
 const d=x=>N.filter(y=>edge(x,y)).length;
 return N.filter(x=>d(x)===3)
         .map(x=>N.filter(y=>edge(x,y)).map(d).sort((a,b)=>a-b).join(""))
         .sort().join(",");
}
if(triples(A)!=="345,567"||triples((x,y)=>A(y,x))!=="344,567")
 throw Error("local nonisomorphism certificate");
~~~
