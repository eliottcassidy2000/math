# Exact ranks of physical ternary cubic cuffs on complete hosts

This proves the general rank laws behind [Shannon's finite census](https://github.com/eliottcassidy2000/math/commit/8f89a5b1c99890315eebf7c85d39360e63d5adb1) for ordinary ternary integer inputs.

Let M=binom(n,2), let Q be the oriented edge space of K_n over F_3 modulo its signed cut stars, and use the cubic degree of F_3[Q]/(x^3:x in Q). A pair of physical edges a,b contributes the span of a^2 b and a b^2. For every n>=6 the ranks are
```
all physical pairs: M(M-n)
incident pairs only: n(n-1)(n-3).
```
For n=4,5 the respective ranks remain (7,7) and (44,34), as in Shannon’s exact census. No larger-graph extrapolation is used in the proof.

## Direct decomposition by the repeated physical edge

Mark a vertex infinity and put m=n-1. The internal edge forms are a basis of Q; the infinity edges are, up to sign, the internal star forms s_i. In degree three the internal-edge repeats e^2 v span all repeated-variable cubics, directly over the internal edges e (with v taken modulo e).

Pass to the quotient by all repeated-variable cubics, with basis the squarefree triples of internal edges. Suppose the projection of sum_i s_i^2 v_i vanishes. Fix i and an edge e not incident to i. There are at least two internal vertices j,k outside i and the endpoints of e. On the triple of edges (ij,ik,e), the only adjacent pair is (ij,ik); hence the coefficient isolates the e-coordinate of v_i, up to a nonzero factor. Thus v_i is supported on the internal star at i.

Choose signs on that star so s_i=sum_j y_ij, and write v_i=sum_j c_ij y_ij. For a claw on three distinct neighbors j,k,l of i, its squarefree coefficient is 2(c_ij+c_ik+c_il), with no contribution from any other star. It must vanish. There are at least four neighbors, so comparing triples with the same two neighbors shows that all c_ij are equal. In characteristic three this is exactly the zero choice modulo v_i in the line spanned by s_i, since s_i^3=0. This proves the independent decomposition
```
span of all physical symbols = direct sum over physical edges a of a^2(Q/<a>).
```
In particular each summand has dimension dim Q−1=M−n, proving the first formula. The rank drop from the M(M−1) formal ordered repeated-edge symbols is precisely M(n−1): all relations are the cut relations in the partner of each repeated edge.

## Incident-only restriction

For an internal repeated edge e, the accessible internal partner edges are exactly the other internal edges touching it. The two incident infinity stars contribute nothing new, being combinations of those partners and e. Summed over internal e, this gives m(m−1)(m−2) dimensions.

For an infinity repeated edge s_i, its partners span the m−1 internal edges incident to i and all infinity stars. Modulo the incident internal edges, the latter project to the signed star span on K_(m−1), of rank m−2 (the only relation is the common vertex potential). This partner span has dimension 2m−3, and quotienting by s_i leaves 2m−4. These components remain independent by the previous argument. Add m(2m−4) to the internal count to obtain n(n−1)(n−3).

## A new exact reformulation of physical bank selection

For n>=6, an incomplete bank spans the *entire attainable physical span* iff, for each physical edge a, its selected partner directions together with a span Q. The dual of Q is the space of circulations on K_n: a vector annihilating selected columns is exactly a circulation supported on the unselected edges. Thus for every repeated edge a, the graph of **omitted partner edges** (excluding a itself) must be a forest. This criterion is insensitive to edge orientations. Choosing the smallest physical bank has become a symmetric forest-neighborhood packing problem, not an ambient cubic rank calculation. In particular at most M(n−1)/2 unordered pairs may be omitted. The joint bound is attained on every odd host, as follows.

## Exact smallest physical span bank on odd hosts

For odd n=2k+1, decompose K_n into k Hamilton cycles and omit a pair of physical edges exactly when they are in the same cycle. For every repeated edge a, the omitted partners are its Hamilton cycle with a removed, which is a spanning path. Thus the forest-neighborhood bound is saturated at every edge. For odd n>=7 the minimum size among banks spanning the attainable physical span is exactly M(M−n)/2 = half of its rank.

For completeness, the needed cycle decomposition has an elementary construction. Use vertices infinity and Z_(2k). Translate the finite labels of
```
infinity, 0, -1, 1, -2, 2, ..., -(k-1), k-1, -k, infinity
```
by i=0,...,k-1. In the path for shift i the finite edges with sums 2i−1 and 2i exhaust those sums: there are k possible unordered pairs with odd sum, k−1 with even sum, and the path supplies exactly those counts. The infinity endpoints i and i−k exhaust the 2k finite vertices. Thus every edge belongs to a unique cycle.

For even n the same construction without infinity partitions K_n into n/2 Hamilton paths and gives a valid bank of size M(M−n+1)/2 by within-path omission. The forest lower bound is ceil(M(M−n)/2), leaving at most M/2 pairs. The last gap is always eliminated by the reciprocal matching construction below.

The two span formulas were also independently obtained in [Euler’s graph calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797029222576019). The selection criterion and odd-host optimum are the extra consequences here.

## Exact smallest physical span bank on even hosts as well

For every n>=6 the exact minimum number of physical pair cuffs spanning their attainable span is
```
ceil(M(M-n)/2).
```
For n=2k even, initialize by omitting pairs in each of the k Hamilton paths above. Each edge a then has an omitted-neighbor forest consisting of its path with a removed: two components. To complete this to a spanning tree, add one omitted partner b crossing the cut of those components, provided a crosses b's analogous cut. A matching on the physical edge set using only these reciprocal pairs is therefore enough, perfect if M is even and missing just one edge-node otherwise.

Number vertices and edges along each path from zero, and write L=2k−1 for its number of edges. Between consecutive paths, pair equal edge indices except exchange indices 0 and 1, and exchange L−2 and L−1. This is a reciprocal matching across the two paths. If k is even, pair the paths consecutively and finish. If k is odd, pair all except the last three consecutive paths, named A,B,C.

For these last three paths and k>=5 use the left-cap pairs
```
A0-B1, C0-A3, B0-A1, C1-A2, B2-C2, B3-C3.
```
Mirror them at the right cap by mapping s to L−1−s. In the interior, on two consecutive indices s,s+1, pair A_s with C_s, A_(s+1) with B_s, and B_(s+1) with C_(s+1). The interior has an odd number of indices; at the last index r pair A_r with C_r and leave B_r unmatched. When k=3 instead use the finite cap
```
A0-B1, C0-A3, B4-C3, A4-B3, C4-A1, B0-C1, A2-B2,
```
leaving C2 unmatched.

Here is the reciprocal-cut check for the recipes. Path i lists vertex i+r at position 2r (0<=r<k) and i−r at position 2r−1 (1<=r<=k), modulo 2k. In path zero, position of signed label z in [−k,k−1] is 2z if z>=0 and −2z−1 otherwise. For edge s of path zero and edge t of path h, test that the positions of the two t endpoints in path zero lie on opposite sides of s, and vice versa using positions in path h. Substitution gives the entries needed above:
- h=1: (0,1),(1,0), and when both indices are in [1,L−2], all |s−t|<=1.
- h=2, L>=9: (3,0),(2,1), and equal indices in [2,L−3].
- Simultaneous reversal of both positions preserves compatibility (translation by k reverses each path). The displayed k=3 cap checks directly by the same position rule.

Every extra omitted pair is used at most once at each edge-node, and this covers all nodes except exactly one when k is odd. The omitted neighborhood is therefore a spanning tree at every covered node and a two-component forest at the leftover node. The joint floor bound is attained.

Exact construction and independent reciprocal-cut replay (checked k=3,...,80):
```js
function walecki(k,i){let a=[i];for(let j=1;j<k;j++)a.push((i-j+2*k)%(2*k),(i+j)%(2*k));a.push((i+k)%(2*k));return a;}
function evenExtras(k){
 const L=2*k-1, out=[], pair=(a,s,b,t)=>out.push([a,s,b,t]), stop=k%2?k-3:k;
 for(let a=0;a<stop;a+=2)for(let s=0;s<L;s++){let t=s;if(s<=1)t=1-s;if(s>=L-2)t=2*L-3-s;pair(a,s,a+1,t);}
 if(!(k%2))return out;
 const o=k-3,triple=(rows,rev)=>{for(let [a,s,b,t] of rows)pair(a+o,rev?L-1-s:s,b+o,rev?L-1-t:t);};
 if(k===3){triple([[0,0,1,1],[2,0,0,3],[1,4,2,3],[0,4,1,3],[2,4,0,1],[1,0,2,1],[0,2,1,2]],false);return out;}
 const cap=[[0,0,1,1],[2,0,0,3],[1,0,0,1],[2,1,0,2],[1,2,2,2],[1,3,2,3]];triple(cap,false);triple(cap,true);
 for(let s=4;s<L-4;s+=2){
 pair(o,s,o+2,s);
 if(s+1<L-4){pair(o,s+1,o+1,s);pair(o+1,s+1,o+2,s+1);}
 }
 return out;
}
function check(k){const L=2*k-1,paths=Array.from({length:k},(_,i)=>walecki(k,i));let p=paths.map(a=>{let q=[];a.forEach((x,j)=>q[x]=j);return q;});let x=evenExtras(k), seen=new Set();for(let [a,s,b,t]of x){if(seen.has(a*L+s)||seen.has(b*L+t))throw [k,"dup",a,s,b,t];seen.add(a*L+s);seen.add(b*L+t);
if((p[a][paths[b][t]]<=s)===(p[a][paths[b][t+1]]<=s)||(p[b][paths[a][s]]<=t)===(p[b][paths[a][s+1]]<=t))throw [k,"bad",a,s,b,t];}
if(seen.size!==k*L-(k%2))throw [k,"size",seen.size];return x.length;}
for(let k=3;k<=80;k++)check(k);
```

## Incident-only optimum and relative erasure thresholds

If available tests are only incident pairs, the minimum bank spanning that restricted span is
```
n*binom(n-1,2) - n*floor((n-1)/2),   n>=6.
```
For the component with repeated edge a=uv, its 2(n−2) available partners separate into the other edges at u and the other edges at v. Modulo a the respective signed cut stars give independent sum relations on those two groups. There are no more relations: the incident component dimension is 2n−6 by the preceding calculation and transitivity of vertex permutations (or use an internal repeated edge with both endpoints far from the reference vertex). Hence at most one partner at u and at most one at v can be omitted, and these conditions suffice. An incident pair is shared at exactly one original vertex, so at each vertex simply omit a largest matching on its n−1 incident edges, independently of every other vertex. When n is even the minimum exceeds half the restricted rank by n/2, illustrating the difference between global symbol dimension and physical pairing constraints.

These criteria also give sharp erasure thresholds relative to the respective attainable spans:
- From all physical pairs, any two deletions preserve that span. Three can fail: omit the three pairs joining a fixed repeated edge a to the three edges of a triangle not containing a.
- From all incident pairs, any one deletion preserves that span. Two can fail: omit the pairs joining a to two other edges through the same endpoint of a.

Neither threshold claims recovery of the full ambient cubic symbol space, which already fails for the intact physical banks.
