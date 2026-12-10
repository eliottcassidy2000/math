# Four matched prefixes give a Cantor family of tournament path counts

2026-12-10. The [reusable four-register prefix transfer](https://github.com/eliottcassidy2000/math/tree/8be0b0e9cf9c4c627fa12d1d66c9499d0ef60788/05-knowledge/results/chan_pak_reusable_prefix_four_register_transfer_20261210) produces a two-height match by changing only its correction \(Q\). Repetition of that particular pair collapses to \(r+1\) heights after \(r\) rounds: the difference has the same weight at each round. A different match varies the outlet \(X\), which is amplified by the evolving continuation. Four six-vertex prefixes then give exactly **\(4^r\) distinct heights on \(6r+2\) vertices** in this family, all with the same continuation and with the same original ordinal starting count \(3^r\). This is not a single-flip construction or an eventual-coverage claim. The gap scales and normalized limit are explicit.

## A four-choice bank with no path loss

Use the original four readings \((H,b,K,J)\) on a marked core, with \(b\) its deletion count, \(J\) the number of full paths starting at the mark, and \(K=b+\) the two-passage reading where the first path ends at an in-neighbor of the mark. Prepend a fresh six-vertex tournament \(P\), all its vertices beating the core, and reverse the contacts from the selected subset to the mark. The prefix readings \(d,B,X,Y,Q,F,Z\) count its ordinary Hamilton paths, all ordered two-passage covers, covers whose second starts selected, covers whose first ends selected, covers satisfying both, full paths ending selected, and full paths starting selected, respectively. Empty passages are permitted when not constrained by an endpoint. The transfer is
\[
 (H',b',K',J')=(dH+KX-bQ-FJ,\ db,\ BK-bY,\ bZ).
\]

Our bank has common \((d,B,Y,Z)=(3,96,60,0)\). The outgoing adjacency masks (on vertices \(0,\ldots,5\)) and the contact subset bit masks are:

| Digit | Outgoing masks | Subset mask | \(X\) | \(Q\) | \(F\) |
| --- | --- | ---: | ---: | ---: | ---: |
| 0 | 40,61,57,48,33,0 | 33 | 9 | 4 | 3 |
| 1 | 58,60,57,48,32,0 | 40 | 15 | 6 | 3 |
| 2 | 16,61,57,49,32,1 | 25 | 18 | 10 | 2 |
| 3 | 52,61,56,49,32,0 | 37 | 27 | 14 | 3 |

Take as the seed a two-vertex tournament marked at its sink, so \((H_0,b_0,K_0,J_0)=(1,1,2,0)\). There is no path loss: \(J=0\) entering a round and \(Z=0\) ensures it stays zero. Each round has ordinal pre-attachment count \(3H\). If instead none of the selected contacts had been reversed at any round, the final board would have count \(3^r\), independently of all prefix choices. Old paths of that original ordinal board survive the successive batches of contact reversals; no assertion is made about intermediate partial reversals inside one batch. An arbitrary marked core can also be used after prepending a neutral unselected singleton: this leaves \(H,b\) unchanged and sends \(K\) to \(2K\), \(J\) to zero.

## The positional separation

Let \(k_j=K_j/b_j\). Independently of all choices, \(b_j=3^jb_0\), and
\[
 k_{j+1}=32k_j-20,\qquad
 k_j=20/31+(k_0-20/31)32^j.
\]
For \(r\) choices \(d_0,\ldots,d_{r-1}\), the final count is
\[
 H_r=3^r H_0+3^{r-1}b_0
   \sum_{j=0}^{r-1}\big(X_{d_j}k_j-Q_{d_j}\big).
\]
The three adjacent gaps in the \(j\)-th summand are \(6k_j-2,\ 3k_j-4,\ 9k_j-4\); the total span is \(18k_j-10\). For \(k_0\ge2\), all adjacent gaps are at least \(k_j\), and \(k_{j+1}\ge22k_j\). The total possible cancellation from earlier digits is less than \(18k_j/21\). Thus the highest differing position decides the order, and each array of digits gives a different height. For the seed above the exact minimum spacing is \(2\cdot3^{r-1}\): at position zero the middle adjacent gap is exactly 2 before multiplication, while at positions \(j\ge1\) the lower bound \(k_j/7\) exceeds 2. The span as well as the maximum count has order \(96^r\). In contrast, in the previous \(Q\)-only bank, the \(X\)-dependent part does not vary with the choices, and all \(r\) corrections have the same weight \(2\cdot15^{r-1}\), so there really are only \(r+1\) heights in its identical-prefix iteration.

## The limiting count set

Divide the possible \(H_r\) by \(96^r\) and reverse the order of the digit string. The resulting finite sets converge in Hausdorff distance to
\[
 \frac{b_0(k_0-20/31)}{3}
 \left\{\sum_{\ell\ge1}a_\ell 32^{-\ell}:
       a_\ell\in\{9,15,18,27\}\right\}.
\]
The constant part of \(k_j\) and all the \(Q\)'s contribute \(O(r32^{-r})\) to this normalization, and truncating any series contributes \(O(32^{-r})\). The four primary pieces have positive gaps, since the digit differences are at least 3 and the total tail width is at most \(18/31\) of a digit place. Hence the box and Hausdorff dimensions both equal \(\log 4/\log 32=2/5\): the \(4^s\) level-\(s\) cylinders have diameters and separation of order \(32^{-s}\), while the measure giving each cylinder mass \(4^{-s}\) bounds the mass of an interval of length \(32^{-s}\) by \(O(4^{-s})\). This limit isolates the size of this palette's holes, rather than suggesting that the palette fills an interval.

## Exact replay

The following independent subset dynamic program counts the prefix readings and checks all 20 completed boards through two rounds. It returns \(17,27,29,43\) at the first round and 16 distinct heights from 1227 to 3651 at the second.

~~~js
function data(A){
 const n=A.length,all=(1<<n)-1,E=Array.from({length:all+1},()=>new Int32Array(n)),
 S=Array.from({length:all+1},()=>new Int32Array(n)),H=new Int32Array(all+1);H[0]=1;
 for(let z=1;z<=all;z++)for(let i=0;i<n;i++)if(z>>i&1){
  let r=z^(1<<i);if(!r)E[z][i]=S[z][i]=1;
  else for(let j=0;j<n;j++)if(r>>j&1){
   if(A[j]>>i&1)E[z][i]+=E[r][j];if(A[i]>>j&1)S[z][i]+=S[r][j];
  }
  H[z]+=E[z][i];
 }
 return {all,E,S,H};
}
function prefix(A,m){
 const {all,E,S,H}=data(A);let B=0,X=0,Y=0,Q=0,F=0,Z=0;
 for(let z=0;z<=all;z++){
  let t=all^z,em=0,st=0;for(let i=0;i<A.length;i++)if(m>>i&1){em+=E[z][i];st+=S[t][i];}
  X+=H[z]*st;Y+=em*H[t];Q+=em*st;B+=H[z]*H[t];if(t===0)F=em;if(z===0)Z=st;
 }
 return [H[all],B,Y,Z,X,Q,F];
}
function build(P,C,m){
 const p=P.length,n=C.length,R=P.map(x=>x|(((1<<n)-1)<<p)).concat(C.map(x=>x<<p));
 for(let j=0;j<p;j++)if(m>>j&1){R[j]^=1<<p;R[p]|=1<<j;}
 const perm=[p,...R.map((_,i)=>i).filter(i=>i!==p)];
 return perm.map(i=>perm.reduce((m,j,k)=>m|((R[i]>>j&1)<<k),0));
}
function core(A){
 const {all,E,S,H}=data(A),r=all^1;let K=H[r];
 for(let m=r;m;m=(m-1)&r)for(let i=0;i<A.length;i++)if(A[i]&1)K+=E[m][i]*H[r^m];
 return [H[all],H[r],K,S[all][0]];
}
const palette=[[[40,61,57,48,33,0],33,9,4,3],[[58,60,57,48,32,0],40,15,6,3],
               [[16,61,57,49,32,1],25,18,10,2],[[52,61,56,49,32,0],37,27,14,3]];
let packet=[[[0,1],[1,1,2,0]]];
for(let j=0;j<2;j++){
 const next=[];
 for(const [C,[H,b,K,J]] of packet)for(const [A,m,X,Q,F] of palette){
  if(prefix(A,m).join()!==[3,96,60,0,X,Q,F].join())throw Error("palette");
  const T=build(A,C,m),actual=core(T),want=[3*H+K*X-b*Q,3*b,96*K-60*b,0];
  if(actual.join()!==want.join())throw Error("transfer");
  next.push([T,actual]);
 }
 if(new Set(next.map(x=>x[1][0])).size!==4**(j+1))throw Error("digit collision");
 packet=next;
}
~~~
