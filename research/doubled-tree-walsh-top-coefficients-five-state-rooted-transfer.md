# A five-state rooted-tree transfer for all doubled-tree Walsh top coefficients

2026-12-25. Answer to the doubled-tree growth question in the [connected defect series](https://github.com/eliottcassidy2000/each-problem/commit/e9bc0cf4c62a61bc44194bc677b478e51f03109c) and [fixed-defect coefficient bounds](https://github.com/eliottcassidy2000/each-problem/commit/d774485499f29cda007166bdd08159c74b0cfb0a). This is a coefficient algorithm for the all-even maximal-edge connected core, not the fluctuations of other cores or of actual Hamilton counts.

Let v=d+2. At maximal even degree 2d+2, an all-even loopless connected defect-d multigraph is a doubled tree (each simple-tree edge twice). The top coefficient of C_d in the quasirandom limit is denoted K_v. There is a recursive five-state rooted tree transfer, not a run-vertex-partition census. It recovers the peer's 1,−7/2,26,−1083/4, and extends:
|v|K_v|
|---:|---:|
|2|1|
|3|−7/2|
|4|26|
|5|−1083/4|
|6|3434|
|7|−49706|
|8|792820|
|9|−109208635/8|
|10|250570262|
|11|−4865719667|
|12|99530953868|
|13|−4281578320371/2|
|14|48422072403912|
|15|−1153650780200443|
|16|29030135981330840|

## 1. Convert the original partition weight into local transition systems

Label the two edge copies of each tree edge. A collection of ordered even-length paths drawn before quotient identification corresponds to a decomposition of these edge copies into oriented trails of positive even length. At each vertex, each internal trail visit pairs two halfedges and endpoints are singles. Conversely a partial matching of incident halfedges at every vertex joins the labeled edge copies into open trails and possibly closed transition cycles. Reject closed transition cycles because original paths have endpoints (an open trail may start and finish at the same original vertex, if its two end halfedges are unpaired). Require every open trail to have even length. These data reconstruct all paths and the vertex partition exactly.

If a vertex has N incident halfedges and p pairs, its preimage block has N−p vertices; hence the absolute Möbius factor is (N−p−1)!. The product of its signs over the tree is (−1)^(m+c−v), with m=2v−2 and c actual trails. Since the simple tree is bipartite, orient its signs from one color to the other; along every even trail exactly half its edges are opposite that orientation. The hom value sign is (−1)^(m/2), including arbitrary actual edge signs (two occurrences per edge cancel the dependence on chosen sign). Thus combined sign is (−1)^(c+1). Each of c trails has two directions on its *labeled edge copies* and c! assignments to ordered run labels, the latter canceled by the original 1/c! factor. The total per-tree contribution is therefore minus the sum of all local matching weights with factor −2 per completed trail, divided by 2^(v−1) for labeling parallel copies and by the tree's automorphism order. Equivalently
    K_v = − Σ_(labeled trees on [v]) W(T) / (v! 2^(v−1)),
where W(T) is the signed transition partition function.

## 2. The five boundary states

Root the tree. A non-root vertex has two external halfedges to its parent. After completing the child subtree, those two boundary strands either connect to one another (state J) or lead separately to terminal endpoints with length-parities (00,01,10,11), counted from the parent. Joined strands have even length, because both boundary ports are at the same parent vertex in a bipartite tree. A completed component contributes −2 iff its two terminal parities coincide. Any transition cycle with no endpoints is rejected. A leaf has local weights J=1,11=1, all others zero.

Suppose a node has h children, j joined states and b total parity-one terminals among the other children. It sees m₁=b, m₀=2(h−j)−b colored terminals, plus two external distinguished terminals if not the root. Let N be the total incident halfedges (2h or 2h+2), and T=N−2j the total terminals including any external ones. The j joined links can be arranged in local chains whose endpoints are terminals or unpaired halfedges at this vertex. A free terminal has its given parity; an unpaired end at this vertex has parity zero.

Pair some terminals and leave the others single. Let a be the number of terminal pairs and L=T−a the number of resulting terminal components. A vertex with two outer distinguished terminals either pairs them (state J) or leaves each in its own component (states 00,01,10,11); traversing its parent edge flips each separate parity. Other terminal pairs must join equal colors, and a singleton free terminal must have color zero. A pair or singleton containing an external terminal is not completed at this step. If e is the number of components containing external terminals (0,1 or2), those involving only free terminals supply (−2)^(L−e).

## 3. Closed local chain generating function

Use x as EGF variable for labeled joined links, y to mark each local halfedge pairing. A chain containing two fixed terminal ports and ℓ joined links has weight 2^ℓℓ! y^(ℓ+1), since each link can be traversed in either direction; with one fixed terminal it has y^ℓ instead. A terminal-free chain with ℓ≥1 links is unoriented, so divide by two; it completes an even trail with factor −2 and has ℓ−1 local joins. Thus the EGF for a set of terminal-free chains is exp(−2x/(1−2xy)). There can be no cycle in this construction. For the fixed terminal matching, the full factor is
    y^a (1−2xy)^(-L) exp(−2x/(1−2xy)).
Extract j! [x^j y^p] and multiply by (N−p−1)! to restore the local Möbius magnitude. Expanding the exponential gives the exact integer local tariff
    B(N,j,a,L) = 2^j Σ_{k=0}^j (−1)^k (j!/k!) binom(L+j−1,j−k) (N−a−j+k−1)!.
Here binomial is zero outside its normal range, with the unique empty generating factor interpreted as one for L=j=0. Multiply B by (−2)^(L−e) and the number of terminal matchings of that kind.

These latter counts are elementary: after placing the outer distinguished terminals, let f₀,f₁ be the remaining colored terminals. If f₁ odd, impossible. Otherwise pair all f₁ parity-one terminals in f₁!/[2^(f₁/2)(f₁/2)!] ways. Choose p₀ pairs of parity-zero terminals in f₀!/[2^p₀ p₀!(f₀−2p₀)!] ways. The rest are single; a is p₀+f₁/2 plus the number of external pairings. Each distinguished external terminal may be paired to another external, to a chosen remaining colored terminal, or be single, giving the indicated output state. This is the full local five-state transfer with no tree topology enumeration.

## 4. Labeled tree recursion

Let A_s(n) be weighted sum for a rooted labeled tree on n vertices with fixed root label and two external halfedges; keep all edge copies labeled and do not divide yet. T(m,h,j,b) counts a forest of h unordered child subtrees on m available named labels, with j joined children and b parity-one terminals. Its recurrence is to pick the child containing the smallest available label:
    T(m,h,j,b)= Σ_(ℓ,s) binom(m−1,ℓ−1) ℓ A_s(ℓ)
        T(m−ℓ,h−1,j−1[s=J],b−b(s)).
Here a size-ℓ child has ℓ choices of its internal root; b(s)=0,0,1,1,2 for J,00,01,10,11. T(0,0,0,0)=1. Evaluate by increasing m; A_s(n) uses T(n−1,...) and the external local tariff; the whole-tree root uses the same T without external terminals. This gives sum over all labeled trees with a fixed root, hence the normalization in §1. All arithmetic is integer until the final division.

Independent Prüfer enumeration of all labeled trees on v≤6, using explicit halfedge partial matchings and the five boundary states, agrees with K₂…K₆, including the three unlabeled v=5 shape weights −249/4,−153,−111/2. The recursive chain tariff avoids that enumeration. The terms through v=16 above are computed by:

```js
const MAX=16, fact=[1n];for(let i=1;i<=2*MAX;i++)fact[i]=fact[i-1]*BigInt(i);
const bin=(n,k)=>k<0||k>n||n<0?0n:fact[n]/(fact[k]*fact[n-k]);
function local(h,j,b,ext){
 let m1=b,m0=2*(h-j)-b,N=2*h+(ext?2:0),nt=N-2*j,ans=Array(5).fill(0n);
 if(!N)return ans;
 function coefficient(a,L){let z=0n;for(let k=0;k<=j;k++){let c=(j===0&&L===0)?1n:bin(L+j-1,j-k);let p=a+j-k;z+=(-1n)**BigInt(k)*fact[j]/fact[k]*c*fact[N-p-1]}return 2n**BigInt(j)*z}
 function free(f0,f1,pe,e,state,w){if(f1%2)return;let k1=f1/2,count1=fact[f1]/(2n**BigInt(k1)*fact[k1]);for(let p0=0;p0<=f0/2;p0++){
  let a=pe+p0+k1,L=nt-a,C=L-e;let count0=fact[f0]/(2n**BigInt(p0)*fact[p0]*fact[f0-2*p0]);
  ans[state]+=w*count0*count1*(-2n)**BigInt(C)*coefficient(a,L)}}
 if(!ext){free(m0,m1,0,0,0,1n);return ans}
 free(m0,m1,1,1,0,1n);
 function ends(k,f0,f1,p,bits,w){
  if(k===2){free(f0,f1,p,2,1+2*bits[0]+bits[1],w);return}
  ends(k+1,f0,f1,p,[...bits,1],w);
  if(f0)ends(k+1,f0-1,f1,p+1,[...bits,1],w*BigInt(f0));
  if(f1)ends(k+1,f0,f1-1,p+1,[...bits,0],w*BigInt(f1));
 }
 ends(0,m0,m1,0,[],1n);return ans
}
let A=[null],T=[new Map([["0,0,0",1n]])];let results=[];
for(let n=1;n<=MAX;n++){
 let m=n-1;
 if(m){
  let map=new Map;
  for(let l=1;l<=m;l++)for(let s=0;s<5;s++)if(A[l][s]){
   let q=bin(m-1,l-1)*BigInt(l)*A[l][s],jb=s===0?1:0,b=s===0?0:s===4?2:s===1?0:1;
   for(let [key,v] of T[m-l]){let [h,j,z]=key.split(",").map(Number),k=[h+1,j+jb,z+b].join(",");map.set(k,(map.get(k)||0n)+q*v)}
  }T[m]=map
 }
 let a=Array(5).fill(0n),g=0n;
 for(let [key,w] of T[m])if(w){let [h,j,b]=key.split(",").map(Number);let z=local(h,j,b,true);for(let s=0;s<5;s++)a[s]+=w*z[s];g+=w*local(h,j,b,false)[0]}
 A[n]=a;
 if(n>=2){let num=-g,den=fact[n]*2n**BigInt(n-1);let u=num<0n?-num:num,v=den;while(v){[u,v]=[v,u%v]}results.push({n,num:String(num/u),den:String(den/u)});}
}
console.log(results)
```

Archive bridges: [injective motif reduction](https://github.com/eliottcassidy2000/math/commit/f3a564318d610436caeb233a7724a5347c64bdc4), [Walsh signed run defects](https://github.com/eliottcassidy2000/math/commit/5e14f47e30c3152bd4a5aa726171250eff3fee0c), [two-shore marked path cancellation](https://github.com/eliottcassidy2000/math/commit/5aeab7b6cdfd3f7d13257d5af0a66b02b3923198). The two strands across each tree edge are a literal two-contact interface as in the portal atlas, rather than a scalar tree count. Next: solve the formal five-type recursion analytically (growth and signs), or extend to the first non-tree cores. No claim of a complete asymptotic Hamilton law at arbitrary degree.
