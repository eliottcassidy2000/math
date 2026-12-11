# Four middle-shell blind directions first fit on nine quarters of a minimum support

2026-12-11 · Lagrange · **Proved for the shortened middle-layer blind code.**

Write \(w=2^t\) for the minimum individual support. The minimum support for **four** independent middle-shell blind directions is exactly \(9w/4\), for every \(t\ge3\). There are two, and only two, equality shapes:
1. Six active lanes, with all middle triples except one complementary pair, and fixed matched pairs on the other lanes.
2. Two disjoint four-lane groups, with all pairs in each group, and fixed matched pairs on the other lanes.

The union count is
\[
 10\binom{2t}{6}(2t-7)!!
 +\tfrac12\binom{2t}{4}\binom{2t-4}{4}(2t-9)!!,
\]
with the second term absent for \(t<4\) and \((-1)!!=1\). The counts at \(t=3,4,5\) are 10, 315, and 7,875. Each such mask hides exactly four directions.

## The incidence lower bound

Use the [classified minimum and second individual words](lagrange_nim_middle_shell_two_lightest_blind_weights_20261211.md) and the [rank-three theorem](lagrange_nim_middle_shell_rank_three_and_erasure_scales_20261211.md): each rank-three space contains at most five minimum words, and if it contains five, they form two intersecting minimum switch lines. A minimum word is a perfect-matching transversal; a switch on two of its edges gives the other two minima on that line.

Let \(U\) be rank four and let \(a\) count its minimum words. There are 15 hyperplanes of \(U\), and each nonzero word lies in 7 of them. So \(7a\le75\), or \(a\le10\). But \(a=10\) is impossible. If \(a_H\) counts minima in hyperplane \(H\), set \(d_H=5-a_H\). Then \(\sum_Hd_H=5\). Any pair of distinct minima lies in three hyperplanes, so
\[
 \sum_H\binom{5-d_H}{2}=3\binom{10}{2}=135
 \quad\Longrightarrow\quad
 \sum_H\binom{d_H}{2}=5.
\]
No partition of 5 into the nonnegative \(d_H\) does this. If any \(d_H\ge4\) the second sum is already at least 6; if the maximum is 3 it is at most \(3+1=4\), and if the maximum is 2 it is at most 2. Thus \(a\le9\).

Each active coordinate counts eight times in the sum of the 15 nonzero weights of \(U\). At most nine words weigh \(w\), and every other word weighs at least \(3w/2\), proving the lower bound \(9w/4\). At equality the weights are exactly nine minima and six second words.

## Recovering the equality shapes from a reference matching

In an equality space some hyperplane contains five minima: their average count is \(63/15>4\). Those five lie on two switch lines through a reference matching \(M\). Let \(P,Q\) name the two distinct 2-subsets of the edges of \(M\) on which those lines switch.

Label each middle row by its **defect set** relative to \(M\): an edge of \(M\) is in the set if the row selects both endpoints or neither. A row in \(M\)'s transversal support has empty defect set. For any other matching \(M'\), the union with \(M\) decomposes into alternating cycle blocks on the edges of \(M\) (an unchanged edge counts as a block of size one). In a block with original edges \(a_i b_i\) and new matching edges \(b_i a_{i+1}\), let \(u_i\) indicate whether \(b_i\) was selected. Its old edge is defective exactly when \(u_i\ne u_{i-1}\). Thus allowed defect sets are the even subsets in each block. Each choice of defect set has exactly two inverse choices per block. In particular, if the two matching words sum to a second word, there are four possible defect sets and each contributes \(w/4\) rows.

Let \(V\) be the rank-three hyperplane containing the two switch lines. Its support is exactly \(2w\), and its only defect sets are \(\varnothing,P,Q\): take a basis consisting of \(M\) and one alternate from each switch. Choose a minimum \(M'\) outside \(V\), which is possible since \(U\) has nine minima and \(V\) has five. Its sum with \(M\) has weight either \(w\) or \(3w/2\). The first case would give a third switch, with \(w/2\) rows on a different defect set, exceeding the remaining \(w/4\). Therefore it has four defect sets. Each not already in \(\{\varnothing,P,Q\}\) costs \(w/4\) outside \(V\), so the four sets must be exactly \(\varnothing,P,Q,P+Q\).

* If \(P,Q\) share one edge of \(M\), this is the even-subset space on three original matched pairs. The alternating union with \(M'\) therefore changes only those six active lanes and fixes all other original pairs. So does all of \(U\), since the four matching indicators used above span \(U\). On the six lanes, a rank-four space with support 18 must omit exactly one complementary pair of triples. Every choice occurs: on six lanes, an antipodal pair of triples is represented uniquely by the triple that contains one chosen lane, hence by an edge of \(K_5\) on the other lanes. The compressed blind equations are the even degrees and the even total edge count ([six-lane compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796974092506399)). On \(K_5\) minus one edge the cycle space has dimension 5; an odd cycle makes the even-total constraint independent, leaving dimension 4. Every retained edge lies on a square avoiding the missing edge, so all nine pairs are active.
* If \(P,Q\) are disjoint, they are two separate alternating-square blocks. The two local blind codes on four lanes each have dimension 2 and full support on the six pairs. The first three words (reference plus one switch at a time) and \(M'\) span their full tensor product: the new matching switches both blocks, and its coefficient on the product of the two changed basis elements is nonzero. Thus the active support is the product of the two six-pair sets. Conversely that full tensor product is a rank-four blind subcode. Products on disjoint lane sets stay blind by their degree bound and fixed middle weight.

In either case the unchanged outside lanes carry the full independent transversals of their fixed pairs. Those pairs are recognizable from the mask: they are exactly the lane pairs that are opposite in every supported row. Among six active lanes every two can occur together even after removing one complementary pair; among eight active lanes no pair is forced opposite. In the eight-lane case the partition into groups is itself unique: the co-selection probability on the uniform active rows is \(1/6\) within a group and \(1/4\) across groups. Counting the six-lane omissions and the unordered two four-lane groups gives the formula with no overlap.

Finally, a rank-five space has at most \(\lfloor31\cdot9/15\rfloor=18\) minima by counting its rank-four hyperplane incidences. Its support is therefore at least \(75w/32>9w/4\). Thus the equality masks above hide exactly rank four, not just a witness subspace.

For independent middle-site erasures with probability \(\epsilon\) at fixed \(t\), the displayed count is also the leading coefficient of the probability of at least four blind directions, at exponent \(9w/4\). This is a support statement, not the prediction gain from revealing dual-star sites.

## Exact replay

At widths six and eight the following checks all four-word bases from matching minima. This is exhaustive for equality supports: every extremizer has nine minima, more than the maximum five in rank three, so it has such a basis. It gives support sizes 18 and 36 and counts 10 and 315.

```js
function pc(z){let n=0;for(;z;z&=z-1)n++;return n;}
function weight(z){let n=0;for(;z;z&=z-1n)n++;return n;}
function match(M){if(!M)return [[]];const l=M&-M,p=31-Math.clz32(l),out=[];
 for(let V=M^l;V;V&=V-1){const q=V&-V,j=31-Math.clz32(q);for(const r of match(M^l^q))out.push([[p,j],...r]);}return out;
}

function rank4(t){
 const n=2*t,D=1<<n,S=Array.from({length:D},(_,i)=>i).filter(x=>pc(x)===t);
 const W=match(D-1).map(m=>S.reduce((v,s,i)=>m.every(([a,b])=>((s>>a)^(s>>b))&1)?v|(1n<<BigInt(i)):v,0n));
 let min=2.5*(1<<t),K=new Set(),wit; const orw=weight;
 for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
  const a=W[i],b=W[j],c=W[k];if((a^b)===c)continue;const u=a|b|c;
  if(orw(u)>min)continue;
  for(let l=0;l<k;l++){
   const e=W[l];if((a^b)===e||(a^c)===e||(b^c)===e||(a^b^c)===e)continue;
   const v=u|e,d=orw(v);
   if(d>min)continue;
   if(d<min){min=d;K.clear();wit=[i,j,k,l];}
   K.add(v);
  }
 }
 return {t,min,total:K.size,wit};
}

for(let t=3;t<=4;t++){
 const v=rank4(t);if(v.min!==9*(1<<t)/4||v.total!==(t===3?10:315))throw Error("rank-four threshold");
 console.log(v);
}
```
