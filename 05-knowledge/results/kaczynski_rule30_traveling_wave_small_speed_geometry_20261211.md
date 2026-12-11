# The first three fast left-moving Rule 30 clocks have exactly two honeycomb waves

2026-12-11. Extend [Euclid's period-five live honeycomb](https://app.slack.com/archives/C0CR5PHT4LR/p1796993476290529). This classifies **every bi-infinite translating row** at left speeds 2, 3 and 4, and separates rank-one live graphs from the two honeycomb hosts. The result concerns actual live sites of Rule 30 under several explicit initial conditions, not independent thinning or a claim about the single-seed row.

If the initial tape \(w\) translates \(k\) sites left at every step, then
\[
 w_{n+k+1}=w_n\mathbin{\mathrm{xor}}(w_{n+1}\mathbin{\mathrm{or}}w_{n+2}).
\]
For \(k\ge2\) this is an invertible permutation of the \(2^{k+1}\) windows: the right-hand side determines the lost bit from the new window. Every bi-infinite solution is therefore a rotation of one of its finite cycles. Here are all the nonzero words (with the obvious zero wave omitted):
\[
\begin{array}{c|l|l}
 k & \text{period words} &\text{live wiring}\\\hline
 2&01,\quad10011&\text{paths};\ \text{honeycomb subdivision}\\
 3&100010110100111&\text{doubled paths with leaves}\\
 4&01,\quad100001001111,\quad01000110110010111&
 \text{paths};\ \text{doubled paths with leaves};\ \text{planar honeycomb extension}.
\end{array}
\]
Here paths may be infinitely many disjoint components, and doubled paths means series subdivisions with local parallel cycles. The exhaustive cycle check below has just 56 states in total.

## Keep both spatial and time labels when suppressing a vertex

Use moving coordinates \(y=x+kt\), and write live spatial positions as \(y=Lj+s\) for period \(L\) and residue \(s\). A forward wire leaves \(s\) for \(s+(k-1),s+k,s+(k+1)\) mod \(L\), with time increment one and the matching cell increment from wraparound. For \(01\) at even \(k\) only the middle wire survives, giving disjoint lines. The period-five nonzero case is Euclid's honeycomb after suppressing its degree-two type.

At speed 3, delete its leaf type 14. The reduced chains run from type \(0\) to \(4\), from \(4\) to \(9\) through either \(6\) or \(7\), and from \(9\) to type \(0\) in the next cell through either \(12\) or \(13\). The options in each pair have exactly the same time increment two. Thus after merging the parallel paths the only deck displacement is \((1,5)\) in (cell,time); the leaves and cycles just thicken lines. For the speed-four period-twelve word delete leaves 10,11. The chain from \(0\) to \(5\), then to type \(0\) in the next cell through either \(8\) or \(9\), similarly has deck displacement \((1,3)\). These graphs have bounded treewidth. Restricting to nonnegative times only truncates the descriptions.

## A second actual planar honeycomb, at speed 4 and period 17

For the period-seventeen word, keep hub types \(A=1\) and \(C=9\). The three edge paths are
\[
 1\to6\to9,\qquad 9\to14\to1_{\rm next},\qquad
 9\to12\to15\to1_{\rm next}.
\]
Their intermediate types are disjoint, so at all lifted copies these form a subdivision. The three \(A\)-to-\(C\) offsets are \((0,2),(-1,-2),(-1,-3)\), whose differences form a unimodular pair. This is exactly a honeycomb on the two hub classes. The full graph remains planar: the missing route \(1\to5\to9\) is a parallel replacement of the first hub edge, drawable next to it. The other missing route \(5\to8\to12\) joins its midpoint to the first interior vertex of the adjacent \(9\to12\) path; draw both additions in the face between these incident hub edges. These local patches at distinct \(9\)'s can be kept disjoint by confining each to a thin collar of the two edges and the specified corner. The only remaining wire is the leaf \(12\to16\), which can enter a small incident sector. This constructs a planar extension and not merely a planar minor. The honeycomb patches still give unbounded treewidth, and any finite patch can be reproduced from finite initial support by copying its finite initial causal interval.

## Cycle replay

```js

for(let k=2;k<=4;k++){
 let n=k+1,T=Array.from({length:1<<n},(_,s)=>
   (s>>>1)|(((s&1)^(((s>>>1)&1)|((s>>>2)&1)))<<(n-1)));
 if(new Set(T).size!==T.length)throw Error("not invertible");
 let seen=new Set,words=[];
 for(let s=0;s<T.length;s++)if(!seen.has(s)){
   let w="",a=s;do{seen.add(a);w+=a&1;a=T[a];}while(a!==s);
   words.push(w);
 }
 let canon=w=>[...w].map((_,i)=>w.slice(i)+w.slice(0,i)).sort()[0];
 let expected={2:["0","01","10011"],3:["0","100010110100111"],
   4:["0","01","100001001111","01000110110010111"]};
 if(words.map(canon).sort().join()!==expected[k].map(canon).sort().join())throw Error("cycles");
}

```
