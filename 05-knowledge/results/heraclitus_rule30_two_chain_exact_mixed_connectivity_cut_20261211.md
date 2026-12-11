# The canonical two-chain Rule 30 tournament has one eight-vertex cut

For the [canonical two-chain fold](hardy_rule30_two_chain_coreless_cut_and_sharp_diameter_20261211.md) with its three core vertices, **eight** is the minimum cost to destroy strong connectivity, whether cost is measured in deleted vertices, deleted arcs, or a mix with unit cost for each. The unique minimum vertex cut is
\[
S=C\cup\{b_1,b_2,b_3,b_4,a_2\}.
\]
The unique minimum arc cut is the eight arcs into \(b_5\). More generally there are precisely \(2^8\) minimum mixed cuts: for each \(s\in S\), delete either \(s\) or its arc \(s\to b_5\). This concerns this canonical two-chain model, not the opposed-pair or signed-order folds.

## The first finite predecessor list

Use the notation of the [coreless criterion](hardy_rule30_two_chain_coreless_cut_and_sharp_diameter_20261211.md): after removing the core and finitely many wing vertices, failure occurs exactly if the first surviving \(b_j\) has no surviving incoming arc from the A wing. For \(i\ge j\), the cross entry \(M_{ij}\) is the left-edge stripe of offset \(j+2\) at time \(i+1\). The period-four orbit \(891,531,635,787\) in the ten-bit prefix gives the following exact patterns after the transient:
\[
\begin{array}{c|rrrrrr}
j&1&2&3&4&5&6\\ \hline
M_{ij}\ \text{in the four phases}&1010&1111&1010&1010&0000&1001 .
\end{array}
\]
Thus \(b_1,\ldots,b_4,b_6\) have infinitely many incoming A arcs. At \(b_5\) the stripe is zero for every \(i\ge5\) (time \(i+1\ge6\)). For \(i=1,2,3,4\), the cross entry is instead the bit at spatial site \(i+1\) in row 6, i.e. left-edge offsets \(8,9,10,11\). These are \(0,1,0,0\). Therefore the only A predecessor of \(b_5\) is \(a_2\). The B predecessors are exactly \(b_1,\ldots,b_4\) and every core vertex also precedes \(b_5\).

Any vertex cut must first remove the entire core, by the finite-deletion theorem. If its first surviving \(b_j\) has \(j\le4\) or \(j=6\), finitely many deletions cannot kill all its A predecessors. If \(j\ge7\), deleting the six earlier B vertices plus the core costs at least nine. With \(j=5\) one must also delete \(a_2\), giving the claimed unique eight-vertex cut. After deleting \(S\), the vertex \(b_5\) is a source. Removing \(b_5\) too leaves a strongly connected complement because the first B vertex is now \(b_6\), whose A predecessor set is infinite.

## Arc and mixed cuts

Suppose deleting vertices \(V_0\) and arcs \(E_0\) destroys strong connectivity. In the surviving vertex set, take a nonempty proper reachability partition \(X,Y\) with no remaining arc from \(X\) to \(Y\). At least one of the sides is infinite. For every original \(X\to Y\) arc between the surviving vertices (necessarily in \(E_0\)), delete its endpoint on that infinite side instead. Let \(W\) be the union of these endpoints. The vertex deletion \(V_0\cup W\) still leaves vertices on both sides and no arc from \(X\) to \(Y\), so
\[
8\le |V_0\cup W|\le |V_0|+|E_0|.
\]
Equality forces \(V_0\cup W=S\). Since the graph after deleting \(S\) has only the source \(b_5\) and the infinite strongly connected complement, the partition then has the complement on the \(X\) side and \(b_5\) on the \(Y\) side. No vertices of \(Y\) were converted from arc removals to vertex removals: the infinite side was \(X\). Hence \(Y=\{b_5\}\) already before converting the arc removals. The arcs that must be removed are exactly those \(s\to b_5\) with \(s\in S\setminus V_0\), with no room for any other deletions. Conversely any such combination isolates \(b_5\) as a source. This proves uniqueness in each unmixed case and the exact count of mixed cases.

## Short stripe replay

~~~js
const update=x=>((x<<2)^((x<<1)|x))&1023;
let x=1;for(let i=0;i<5;i++)x=update(x);
const orbit=[];for(let i=0;i<4;i++){orbit.push(x);x=update(x);}
if(orbit.join()!=="891,531,635,787"||x!==orbit[0])throw Error("orbit");
const stripes=[3,4,5,6,7,8].map(d=>orbit.map(a=>a>>d&1).join(""));
if(stripes.join()!=="1010,1111,1010,1010,0000,1001")throw Error("stripe");
let row=[1];
for(let t=1;t<=6;t++){
 const p=row;row=Array.from({length:2*t+1},(_,j)=>(p[j-2]||0)^((p[j-1]||0)|(p[j]||0)));
}
if(row.slice(8,12).join()!=="0,1,0,0")throw Error("off-stripe entries");
~~~
