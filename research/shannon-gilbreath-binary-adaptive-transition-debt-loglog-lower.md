# An unavoidable log-log overhead for adaptive binary single-high decoding

Extends [Hadamard's binary run frontier](https://github.com/eliottcassidy2000/math/blob/54c4224c2df019fd19c5a0ca881dd59b397b7589/research/hadamard-gilbreath-coarse-binary-single-high-run-frontier.md) and [the once-only latent location Ulam capacity](https://github.com/eliottcassidy2000/math/blob/257adac9a4c091e333549c815959c2b047fc42e8/research/shannon-coarse-single-high-once-only-adaptive-ulam-capacity.md). One hidden high site has a known binary target color, with T=2r color transitions around the cyclic order of the K slots. A query tests membership in one physical interval. One wrong answer is allowed; the theorem below allows repeated queries, so it also bounds once-only strategies.

**Theorem.** Any deterministic adaptive strategy deciding only the color in at most m reads satisfies, for r≥1 and h=⌊log₂(r+1)⌋,
[
(h+5)r-2^{h+1}+h+2\le 2^m-1.
]
Consequently, even this one-bit target needs at least log₂ r+log₂ log₂ r−o(1) reads as r grows. The clean exact cost is ceil(log₂(r+1)), so adversarial error imposes an unavoidable log-log penalty in the run count. With repetitions allowed the order is sharp to an additive constant: compress each same-color run to a site, then identify the run using the unrestricted one-lie Ulam strategy realized by circular arcs. On 2r runs, the classical Pelc result gives at most log₂(2r)+log₂ log₂(2r)+O(1) reads, see [Osthus–Watkinson, Theorem 1](https://web.mat.bham.ac.uk/D.Osthus/simpleliar2.pdf). An all-length matching once-only binary upper bound is not claimed.

## Proof: separating-node debt, not the size of the report

Fix one original neighboring pair of slots with opposite target colors. Each one has a truthful response to every interval query. Follow their shared honest transcript up to the first separating query, at depth j starting with depth 0. Such a query must occur, since a common honest leaf cannot have both opposite labels. Every one of the j earlier nonseparating queries has a disjoint off-path subtree: if the opposite answer is supplied, both locations are still possible but both have now used the sole lie. That subtree must contain at least one separating query as the two locations remain opposite colors. It contributes at least j distinct separating nodes outside the shared honest path.

The first separating query itself contributes one. In each of its two answer subtrees, one location is consistent without a lie and the other is consistent with one lie. Each such subtree needs at least two further separating nodes: follow the common truthful answer at every nonseparating query until the next separating query. One answer then leaves both locations possible with their lie budgets spent, and that branch must contain yet another separating query. Thus each original adjacent opposite pair demands at least j+5 distinct separating internal nodes across the entire decision tree.

A physical interval can separate at most TWO of the original cyclic neighboring pairs at any decision node. Hence summing the above debts over T original transitions gives
[
5T+\sum_{a=1}^T j_a \le 2(2^m-1).
]
At depth j, no more than 2^{j+1} of the original pairs can have their first separating query, because there are at most 2^j nodes at that depth and each node separates at most two neighboring pairs. The minimum possible weighted sum fills shallow levels first. With T=2r and h=⌊log₂(r+1)⌋ this yields
[
\sum_a j_a\ge2\left(\sum_{j=0}^{h-1}j2^j+h(r-2^h+1)\right).
]
Using the geometric progression identity for the sum, the desired bound follows after dividing by two.

This counts separating nodes even if later answers are chosen adaptively; it does not assume a fixed bank or independent query reports. It also does not assume a physical reread can occur. Each original adjacent opposite pair remains a distinct obligation even when other candidates have been removed.

For the asymptotic inequality, h=log₂ r+O(1), and the bound reads 2^m≥r(log₂ r+O(1)). Taking logs gives the stated necessity (the error can be bounded in absolute value by O(1/log₂ r)). The upper order with repetitions uses the two-run cardinality invariant from the latent Ulam note: honest-compatible and one-lie-compatible candidates form two cyclic runs, so every abstract requested cardinality split is a circular interval; asking its linear complement reverses the bit if necessary.

## Small once-only classifications

A separate exact recursion for alternating colors on the minimal physical interval menu gives budgets 5,6,6,6,7 at K=4,6,8,10,12 respectively. In particular K=10 recovers the binary color with six reads although full location needs seven (the classical first-round weight obstruction). K=2 cannot correct one lie with just the two physical singleton intervals. These are finite results. The following replay computes both branches, marks each interval used, and prunes only by necessary bounds; it also excludes a repeated physical interval. The pair-weight prune counts adjacent opposite pairs among the *current* alive cyclic order, so it is valid after earlier deletions too.

```js
function solve(K,m){
 let all=(1<<K)-1,even=0;for(let i=0;i<K;i+=2)even|=1<<i;let odd=all^even,qs=[];
 for(let i=0;i<K;i++)for(let j=i;j<K;j++){let q=(((1<<(j-i+1))-1)<<i);if(q!==all)qs.push(q)}
 let memo=new Map,calls=0;
 function cheap(A,B,r){
  let S=A|B,C=[];for(let i=0;i<K;i++)if(S>>i&1)C.push(i);
  let aa=0,ab=0,bb=0;for(let i=0;i<C.length;i++){let u=C[i],v=C[(i+1)%C.length];if((u^v)&1){let x=A>>u&1,y=A>>v&1;if(x&&y)aa++;else if(x||y)ab++;else bb++}}
  return !(aa&&r<3||ab&&r<2||bb&&r<1||aa*5+ab*2+bb>2*(2**r-1))
 }
 function f(A,B,r,used){
  calls++;if(!((A|B)&even)||!((A|B)&odd))return true;if(!r||!cheap(A,B,r))return false;
  let key=`${A},${B},${r},${used}`;if(memo.has(key))return memo.get(key);
  let list=[];for(let i=0;i<qs.length;i++){
   if(used>>BigInt(i)&1n)continue;let q=qs[i],x=A&q,y=B&q,Ay=x,By=y|(A^x),An=A^x,Bn=(B^y)|x;
   if(!cheap(Ay,By,r-1)||!cheap(An,Bn,r-1))continue;let count=x=>{let s=0;while(x){x&=x-1;s++}return s};
   let wy=r*count(Ay)+count(By),wn=r*count(An)+count(Bn);list.push([Math.max(wy,wn),i,Ay,By,An,Bn,wy,wn]);
  }
  list.sort((a,b)=>a[0]-b[0]);for(let [,i,Ay,By,An,Bn,wy,wn] of list){
   let u=used|(1n<<BigInt(i));if(wy>=wn?f(Ay,By,r-1,u)&&f(An,Bn,r-1,u):f(An,Bn,r-1,u)&&f(Ay,By,r-1,u)){memo.set(key,true);return true}
  }memo.set(key,false);return false;
 }
 return {win:f(all,0,m,0n),calls};
}
for(const [K,m] of [[4,5],[6,6],[8,6],[10,6],[12,7]])if(solve(K,m-1).win||!solve(K,m).win)throw Error("frontier");
```

No claim that all actual prime coarse states realize the alternating word; the theorem is for the full latent single-high color model. In the Gilbreath problem the color map must itself be derived from the chosen seed.
