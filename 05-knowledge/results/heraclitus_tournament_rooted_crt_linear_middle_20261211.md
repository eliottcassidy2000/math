# The simultaneous rooted CRT selector needs only a linear number of middle bits

The [two-address selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796959785605349) and its [odd-phase extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796959803507429) allow both rooted endpoint counts of one strong tournament to be prescribed modulo powers of two and an odd \(M\), with a single compatibility modulo 3. The odd-modulus cost can be reduced from \(O(M\operatorname{ord}_M(2))\) to **\(10M+5\) middle bits**. No periodic repetition of adjacent columns is needed. In particular the construction uses at most \(a+b+10M+8\) vertices for two dyadic depths \(a,b\) and the two odd residues. The order of 2 can be much larger than the cost of the actual binary subset sum.

## 1. Rotating generating pairs still fill the residue group

Let \(G\) be a quotient of \((\mathbb Z/M)^2\) of order \(M^2/g\). Suppose each successive pair \((u_j,v_j)\) generates the same \(G\), and each generator has order dividing \(M\). The finite subset sums obtained by taking either, both, or neither element of each pair fill \(G\) after at most \(5M+2\) pairs.

For a nonempty proper reachable set \(S\), lift it under the surjection that maps the coordinate generators of \((\mathbb Z/M)^2\) to the current pair. The lift \(E\) has size \(g|S|\) and complement of size \(g(|G|-|S|)\). We need only an elementary directed boundary estimate (compare the discrete-torus isoperimetric problem of [Bollobás and Leader](https://epubs.siam.org/doi/abs/10.1137/0403004)):
\[
| (E+\{0,(1,0),(0,1)\})\setminus E|
\ge\frac{1}{\sqrt2}\sqrt{\min(|E|,M^2-|E|)} .
\]
For \(|E|\le M^2/2\), a nonempty nonfull row gives a new site in the horizontal direction, and a nonempty nonfull column a new site in the vertical direction. If there is no full row or column, the number of nonempty rows times the number of nonempty columns is at least \(|E|\); use the larger number. If just one direction has a full line, all the lines of the other direction are partial. If both have a full line, every row is nonempty and at least \(M/2\) rows are partial, which is enough. For larger \(E\), apply the same argument to the complement. In either direction a cyclic line has the same number of \(E\)-to-complement transitions as reverse transitions, so a lower bound in a single direction on the complementary set's outgoing edges gives the same lower bound for \(E\). Within one direction all the new sites are distinct.

The directed neighborhood descends exactly through the surjection, so the reachable size \(s\) grows by at least \(c\sqrt{\min(s,H-s)}\), where \(H=|G|\) and \(c=(2g)^{-1/2}\). In the first half, \(\sqrt s\) increases by at least \(c/3\) in each step using \(s\ge1\) and \(c\le1\). In the second half, \(\sqrt{H-s}\) decreases by at least \(c/2\) until it is zero. Since \(\sqrt{H/2}/c=M\), even allowing one extra step per phase gives \(5M+2\) pairs. The proof applies anew for each pair and makes no assumption that their coordinates or bases ever repeat.

## 2. Application to the rooted Hamilton counts

In the deletion tournament on \(0,1,\ldots,m+1\), all edges go forward except \(m+1\to0\). Let the marked root \(x\) receive edges from the selected interior vertices \(i=1,\ldots,m\) and send to the complementary interiors and the two endpoints. For an interior vertex \(i\), the base number of Hamilton paths ending there is \(2^{i-1}\): a path uses the backward arc, the vertices larger than \(i\) all precede that arc, and each smaller interior vertex can lie on either side. The corresponding start count is \(2^{m-i}\) by reversal. Each boundary vertex has both counts one. Thus for the selected bit word with value \(N\) the rooted counts on the extended tournament are \(e=N\) and \(s=2^m+1-\operatorname{rev}_m(N)\). A fixed spare selected bit ensures strongness: the deletion tournament is already strong, and \(x\) has an in-neighbor plus its boundary out-neighbors. For \(m\ge2\), the deletion degrees distinguish all vertices except the two top-degree vertices and the two bottom-degree vertices, each pair fixed pointwise by the direction of its internal edge. In particular the root stabilizer is trivial here.

Pin the low \(a\) and high \(b\) bits using the required dyadic residues of \(e\) and \(s\), respectively, and reserve one further bit to make the extension strong. Each remaining consecutive bit \(i\) in zero-based indexing contributes the column \((2^i,2^{m-1-i})\) to \((e,\operatorname{rev}_m(e))\bmod M\). Adjacent columns have determinant \(-3\cdot2^{m-2}\) and a unit entry, hence their span has index \(g=\gcd(3,M)\). If \(g=3\) every column satisfies \(y\equiv2^{m-1}x\bmod3\), so adjacent columns all span exactly that subgroup. When \(g=1\) the span is the whole square. The pinned contributions are already in the subgroup and do not alter the only compatibility \(s+2^{m-1}e\equiv2^m+1\bmod3\) when \(g=3\). Apply the pair-growth lemma to \(10M+4\) consecutive unpinned bits. With the spare bit there are \(m=a+b+10M+5\) bits and \(m+3\) vertices. For \(M=1\) no odd selector is needed. This concerns marked start and end counts, not the total Hamilton count or two-path sidecar.

A deterministic subset-sum scan retaining predecessors can construct a word; for the stated bound the reach set contains at most \(M^2\) entries throughout. For the sample \(a=b=0,\ m=10M+5\), the exact replay fills the odd image for every odd \(3\le M\le121\); in this sample the initial \(24\) free bits always suffice. The finite sample is a check, not a replacement for the growth proof.

~~~js

function scan(M) {
 const g=M%3===0?3:1,H=M*M/g,m=10*M+5,bitpow=Array(m+1).fill(1);
 for(let i=1;i<=m;i++)bitpow[i]=2*bitpow[i-1]%M;
 let reach=new Set([0]), first;
 for(let i=0;i<m-1;i++){
   const x=bitpow[i],y=bitpow[m-1-i];
   const nex=new Set(reach);
   for(const z of reach)nex.add(((Math.floor(z/M)+x)%M)*M+(z%M+y)%M);
   reach=nex;
   if(reach.size===H){first=i+1;break;}
 }
 if(first===undefined)throw Error("coverage "+M);
 for(const z of reach)if(g===3 && (z%M-bitpow[m-1]*Math.floor(z/M))%3!==0)throw Error("compatibility");
 return first;
}
let record=[0,0];for(let M=3;M<=121;M+=2){const k=scan(M);if(k>record[1])record=[M,k];}
if(record.join()!=="65,24")throw Error("replay "+record);

~~~
