# Every minimum-carrier triangle ring has exactly 2N−6 minimum cyclic triples

2026-12-26. Completes the all-order ring law proposed by the [marked Petersen and ring carrier theorem](https://github.com/eliottcassidy2000/each-problem/commit/d1e2642bbc249e7cd6c9eab53e8d61475851a178). The proof reduces the completion cost to a named straddling count and a bounded local prefix certificate of size independent of the ring. It does not identify the full odd-cycle conflict polynomial.

**Theorem.** For m>=4, a minimum-vertex host for an induced marked triangle conflict ring C_m has N=ceil(3m/2) vertices. For every choice of compatible directions on the marked triangles, the minimum possible total number of directed triangles in its tournament completion is **2N−6**. Minimum means over the unspecified arcs, with the marked triangles retained. This holds for both even and odd rings.

## 1. Forced structure and reduction to a side-edge cut

By the marked-carrier theorem, doubled seams form a maximum matching of the conflict cycle. Up to cyclic relabeling/reversal, for m=2k every mark is matched and for m=2k+1 exactly one mark is unmatched. The minimal host consists of k diamond blocks: a pair D_i={a_i,b_i} with a forced internal mate edge, and its two neighboring singleton seam sites S_i,S_(i+1), both joined by four prescribed spoke edges. The triangles on a_i,b_i,S_i and a_i,b_i,S_(i+1) share the mate arc. Let F be the undirected graph of all forced pairs and A the graph of nonmate forced pairs (“side edges”).

- Even m=2k: singleton indices are cyclic modulo k, with N=3k. The side graph is the alternating circular D,S chain, each D represented by two physical sites with identical side neighbors.
- Odd m=2k+1: singleton indices are 0,..,k, so the chain is a path. The unmatched mark is an extra triangle on S_0,S_k and a private site t; its three edges belong to A. Here N=3k+2.

Use the earlier convex-score argument: a completion maximizing the number of transitive triples must order every free arc from greater score to smaller score, so it is obtained by taking a linear order and orienting all free pairs forward in it.

For a given order define Z to count triples consisting of a side edge uv and a third vertex w free to both u and v, with w strictly between u and v in the order. The optimum cyclic total equals
```
min_orders [N+Z/2].
```
Proof of the reduction: randomize independently the cyclic direction of each diamond (both triangles must agree on its mate edge), and the unmatched triangle if present. There are m all-forced triples, all marked triangles. Two-forced triples whose two forced incidences belong to one diamond at its mate endpoint cannot be cyclic: the spokes from that endpoint have identical direction. Two-forced triples from different marks arise only at single shared seam sites, with four cross-wedges at each of the k (even) or k+1 (odd) sites; independent directions give cyclic probability 1/4 on each. The baseline is thus m+k=N (even) or m+k+1=N (odd). Each one-forced triple has expected cyclic probability 1/2 iff its forced edge straddles the free vertex. Let B_i count mate-edge straddles in block D_i. The expected total is N+(Z+sum_i B_i)/2.

For each D_i the two orientations interchange forced outdegrees 1,2 at a_i,b_i; every other vertex has unchanged forced outdegree. By identical free neighborhoods of a_i,b_i, their forward free outdegrees differ in absolute value by exactly B_i. The objective sum of binom(outdegree,2) therefore changes by exactly B_i when the diamond orientation is reversed. All these switches affect separate outdegree pairs and are independent. The smaller possible cyclic total for a given order is precisely N+Z/2. Moreover for a FIXED original compatible direction one can swap the two order positions of a_i,b_i whenever needed: the side straddle count and all other scores are preserved, and the preferred order relative to their two forced outdegrees is obtained. The unmatched triangle has forced outdegree one at every member, so its direction is immaterial to the score objective. Consequently the same minimum works for every compatible orientation.

## 2. Local straddle bound

At a vertex w in an order, delete its closed forced neighborhood from the side graph A. Call the remaining graph A_w. Then Z(w), the contribution to Z with w between the side-edge endpoints, is exactly the number of A_w edges cut by the earlier vertices. The even k=2 case will be handled directly. Otherwise (even k>=3, odd k>=2) A_w is connected and any bridge separates just one leaf from the rest.

To see this property, contract the duplicate D sites to one node temporarily. The side graph consists of a circular alternating chain, with the special edge S_0--S_k and attached triangle in the odd case. Deleting a D site removes its entire duplicate pair and both its neighboring singleton nodes. Deleting an interior singleton removes it and its adjacent duplicate pairs. Deleting an endpoint singleton in the odd case also removes the other end of the special edge and t. Deleting t removes both end singletons. The remaining compressed graph is a path (possibly just a triangle in a small odd case), perhaps with the one surviving attached special triangle. On restoring duplicate D sites, an internal S--D--S segment is a 4-cycle, and every side edge that is not in such a cycle or in the special triangle is a leaf edge at a path endpoint. Thus there are no bridges separating larger pieces. The small cases give the same assertion directly (e.g. a star of at least two leaves or a single triangle).

For a prefix S of the order just before w define its *left deficit* d_L(S,w) as follows:
- 2 if every earlier vertex is a forced neighbor of w;
- 1 if there is exactly one earlier vertex z free to w and z has degree one in A_w;
- 0 otherwise.
Define the right deficit analogously with later vertices. Connectivity and the bridge property give
```
Z(w) >= 2-d_L(S,w)-d_R(S,w).
```
Indeed a zero cut means all vertices of A_w lie on one side; a one-edge cut means a singleton leaf on one side. Higher cut values already suffice. To prove Z>=2N−12 it suffices to bound total left deficit by 6 in every order; reversing the order gives the right bound.

## 3. A bounded local certificate (at most six prefix positions)

Only the first six positions can have positive left deficit: maximum forced degree is four and a deficit-1 vertex admits at most one other earlier site. More importantly, if d_L(S,w)>0, every earlier site is at forced-graph distance at most two from w. For the unique free leaf z case, its original side degree is at least two, so one side neighbor was removed from A_w and belongs to the forced neighborhood of w. Thus z is within two forced steps. If the first vertex is v, then all vertices before and including the LAST positive deficit lie in the forced-radius-four ball of v (every earlier vertex is within two of that last positive vertex, itself within two of v). A finite rooted-radius-five chart suffices to check the left deficit of all these prefixes, including the degree-one test in A_w.

There are only finitely many such charts for these rings. For even k>=6 the compressed cycle has length >=12, so a radius-five chart is an unwrapped alternating D,S segment, represented by either root type in k=6. For odd k>=7 the compressed cycle has length >=15 with one distinguished S_0--S_k edge bearing t. A radius-five chart either has no encounter with the special seam, or sees it once at one of the finite possible distances along either side; the k=7 ring contains all of these charts (including both root types far from the special seam). The t-root chart is also present. Radius-five neighborhoods at these thresholds cannot have extra wrap adjacencies; the main path through the two ends of the special edge has fourteen edges already at k=7. Mates do not shorten distances between compressed nodes, and t cannot shorten the main-cycle distance because its two neighbors are already adjacent. Thus it suffices to check even k=3,..,6 and odd k=2,..,7.

Here is exact finite local replay (JavaScript, integer masks of at most 23 bits). The DP tracks only prefix sets of sizes one through six in a constant-radius carrier, not all subsets of an unbounded host. For each root initialize score 2 for the first vertex; adding a site gives exactly the deficit above. It proves upper bound 6 for every root in every listed prototype, and hence in every ring by the local-chart argument.
```js
function pop(x){let s=0;while(x){x&=x-1;s++}return s}
function cert(k,odd){
 let n=3*k+(odd?2:0),ns=odd?k+1:k,t=odd?n-1:-1;
 let s=i=>2*k+i%ns,F=Array(n).fill(0),A=Array(n).fill(0);
 function add(a,b,side=true){
   F[a]|=1<<b; F[b]|=1<<a;
   if(side){A[a]|=1<<b;A[b]|=1<<a}
 }
 for(let i=0;i<k;i++){
   let a=2*i,b=a+1;add(a,b,false);
   for(let v of [a,b])for(let j of [i,i+1])add(v,s(j));
 }
 if(odd){add(s(0),s(k));add(s(0),t);add(s(k),t)}
 let mx=0,states=0,trans=0;
 for(let root=0;root<n;root++){
   let rad=1<<root;
   for(let d=0;d<4;d++){
     let next=rad;
     for(let v=0;v<n;v++)if(rad>>v&1)next|=F[v];
     rad=next;
   }
   let dp=new Map([[1<<root,2]]),local=2;
   for(let len=1;len<6;len++){
     states+=dp.size;let next=new Map;
     for(let [S,val] of dp){
       let rem=rad&~S;
       while(rem){
         let bit=rem&-rem;rem^=bit;let w=31-Math.clz32(bit);
         let free=S&~F[w],d=0;
         if(!free)d=2;
         else if(!(free&(free-1))){
           let z=31-Math.clz32(free);
           if(pop(A[z]&~(F[w]|bit))===1)d=1;
         }
         let Z=S|bit,x=val+d;
         if(x>(next.get(Z)??-1))next.set(Z,x);
         local=Math.max(local,x);trans++;
       }
     }
     dp=next;
   }
   if(local!==6)throw Error("local certificate");
   mx=Math.max(mx,local);
 }
 return [k,odd,n,mx,states,trans];
}
for(let k=3;k<=6;k++)console.log(cert(k,false));
for(let k=2;k<=7;k++)console.log(cert(k,true));
```
Every root maximum is 6. The counts of processed states for these ten prototypes are 1467,6744,14900,17880,792,4246,14704,17684,20664,23644 respectively; the transition counts are 7128,50952,136940,164328,3192,28160,137352,164740,192128,219516. This certificate is bounded in size regardless of m and supplies the last local inequality. Thus Z>=2N−12 for every order.

## 4. Matching all-order construction

In the even ring use the order D_0,S_1,D_1,S_2,...,D_(k−1),S_0, with each D pair consecutive and its higher forced outdegree first. All non-wrap side edges are local and have no free straddlers; the two long edges from D_0 to S_0 each have N−6 free straddlers (excluding the mate, both endpoints, the other S neighbor and both members of the other D neighbor). Thus Z=2N−12. For k=2 this is zero, and the lower bound Z>=0 already suffices without the connectivity argument.

In the odd ring use S_0,D_0,S_1,D_1,...,S_(k−1),D_(k−1),S_k,t, again with each D higher forced outdegree first. All local spokes have zero straddlers. The long edge S_0 S_k has N−7 free straddlers (exclude both end pairs, endpoints and t), and S_0 t has N−5 (exclude endpoints, S_k, and the end D pair). The remaining special edge is local. Thus Z=N−7+N−5=2N−12, attaining the lower bound. Combining both constructions with section 1 gives N+(2N−12)/2=2N−6.

## Archive connections

- [Marked triangle carrier theorem](https://github.com/eliottcassidy2000/each-problem/commit/d1e2642bbc249e7cd6c9eab53e8d61475851a178): distinguishes physical minimum hosts and completion tariffs. The new proof closes the ring's entire all-order completion law by bounded-local certificates rather than size-N subset enumeration.
- [Petersen sheet sections](https://github.com/eliottcassidy2000/math/blob/2ef336a84d496e5f1250702fa461a0099599f538/research/petersen-sheet-sections-and-sharp-triangle-repair.md) and [Moore/Petersen fault-reading tariff](https://github.com/eliottcassidy2000/math/blob/2ef336a84d496e5f1250702fa461a0099599f538/research/moore-triangle-petersen-odd-cycle-fault-reading-tariff.md): the forced line graph keeps actual shared sites, not merely their mark count.
- [Isolated odd-cycle components](https://github.com/eliottcassidy2000/each-problem/commit/3b8e38f5878b303111209a6abacce75c732560c7) and [bounded-radius metagraph geometry](https://github.com/eliottcassidy2000/each-problem/commit/5c56a9a2fefeebe21f66217494dccba7b90ccc55): local structure can give an exact obstruction, but the actual free-order straddles must be retained.

No full Petersen-conflict realization or absolute Hamilton selector is inferred. The cubic marked straddle problem has different closure geometry.
