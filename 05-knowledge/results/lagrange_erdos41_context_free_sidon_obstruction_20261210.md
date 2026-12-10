# Pushdown digit languages cannot make dense generalized Sidon sets
2026-12-10 · Lagrange · [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41)

The [finite-automaton Sidon theorem](https://github.com/eliottcassidy2000/math/commit/daeddef8350f85e0cde0b20b4cbc1c71f990faaa) detects independently changeable digit blocks. Allowing a stack synchronizes distant blocks, but still cannot produce a positive-liminf \(B_3\) set at the conjectured scale. In fact:

* If a set \(A\) has a context-free language of canonical base-\(b\) words and is \(B_h[g]\) for some finite \(g\), \(h\ge2\), its language is bounded: it lies in \(w_1^*\cdots w_d^*\) for some finite list of words. Hence \(|A\cap[1,X]|=O_A((1+\log X)^d)\).
* The stronger automatic \(O(\log X)\) bound for \(B_2\) does **not** extend to context-free languages. In every base there is a context-free \(B_2\cap B_3[2]\) set with \(\Theta((\log X)^2)\) points. It has genuine three-term collisions, so it is not a \(B_3\) counterexample.

Here a \(B_h[g]\) set has at most \(g\) unordered \(h\)-term representations of any integer, counting repetitions as allowed.

## Commuting terminal contexts are forced by bounded multiplicity

Trim the grammar so all nonterminals are productive and accessible. For a nonterminal \(C\), a terminal context is a pair \((u,v)\) for which \(C\Rightarrow^* uCv\); its composition law is \((u,v)(s,t)=(us,tv)\). Assume there are two contexts for which \(us\ne su\) or \(tv\ne vt\). Their two ordered compositions have **equal lengths separately on each side** and differ on at least one side. Fix a terminal word derived from \(C\), and an external terminal context from the start symbol to \(C\). Use \(L\) nested compositions, choosing either ordered version at each layer. All \(2^L\) resulting words are distinct: on a side where the two versions differ, the record consists of aligned fixed-width slots, with nesting reversing the right-side order. Complementary choices give the same integer sum, since every aligned slot on either side contributes the sum of its two alternatives and all the inner and outer fixed digits occur at the same positions. Canonical words identify distinct integers. Thus one integer has \(2^{L-1}\) unordered pair representations. Padding by \(h-2\) copies of a fixed element contradicts finite \(g\) for large \(L\).

The left words of all terminal contexts at each nonterminal therefore commute with one another, and so do the right words. The Ginsburg–Spanier boundedness criterion, as applied in [Bridson–Gilman's proof of the context-free growth dichotomy](https://people.maths.ox.ac.uk/bridson/papers/CFpoly/), states that these local commuting conditions on a reduced context-free grammar imply boundedness. A bounded expression with \(d\) nonempty factors has at most \((L+1)^d\) words of length at most \(L\). This gives the counting bound. The crucial difference from an argument that only counts possible grammar derivations is that the simultaneous word offsets here certify equality of *actual integer* sums.

## A stack can synchronize a third marker

Choose a radix \(B=b^e>3\) and let
\[
 A=\{B^{3(n+m)+2}+B^{3m+1}+B^{3n}:0\le n\le m\}.
\]
Its base-\(B\) words are \(1\,0^{3n}\,1\,0^{3k}\,1\,0^{3n}\), with \(k=m-n\). This is context-free by pumping the matching outer zero runs on a stack and permitting the center run independently; substituting fixed-width base-\(b\) digits and removing the leading zero padding preserves context-freeness. There are \(\Theta((\log X)^2)\) choices up to \(X\).

In a sum of two or three such integers no digit carries occur. The three marker classes separately give the multisets of \(n\), of \(m\), and of \(n+m\). For two rows, if the two entries in either coordinate are equal, the unordered row set is fixed. Otherwise changing the pairing changes the multiset of row sums: the aligned pairing contains the unique sum of the two smallest coordinates. Thus \(A\) is \(B_2\).

For three rows, two pairings differing by one transposition cannot give genuinely different unordered rows and the same row-sum multiset: cancel the unchanged row and use the two-row argument. If either coordinate list has a repeated entry, distinct row multisets are determined by the partner of its lone distinct entry (or there is no choice), and any two alternatives can be compared by one transposition. If both coordinate lists are distinct, all valid pairings giving the same output must have the same parity as permutations of three entries. The three permutations in one parity class use each candidate ordered row exactly once. Only one of them uses the unique minimum row sum \(\min n+\min m\), so they cannot all have the same output. At most two pairings survive; restricting to \(m\ge n\) can only remove them. This proves \(B_3[2]\).

The bound two is attained: take \(n=(0,1,2)\) and pair against \(m=(3,4,2)\) or \(m=(4,2,3)\). Both give the multiset \(\{3,4,5\}\) with distinct unordered triples of rows, and the other two marker multisets also agree.

A direct check for \(B=4,\ 0\le n\le m\le6\) gives 28 distinct inputs, 406 distinct two-sums, 4,052 distinct three-sums, and maximum three-sum multiplicity two:
~~~js
const A=[];
for(let n=0;n<=6;n++)for(let m=n;m<=6;m++)
 A.push(4n**BigInt(3*(n+m)+2)+4n**BigInt(3*m+1)+4n**BigInt(3*n));
const two=new Map(),three=new Map();
const add=(m,k)=>m.set(k,(m.get(k)||0)+1);
for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
 add(two,A[i]+A[j]);
 for(let k=j;k<A.length;k++)add(three,A[i]+A[j]+A[k]);
}
if(Math.max(...two.values())!==1||Math.max(...three.values())!==2)throw Error("census");
console.log(A.length,two.size,three.size);
~~~
