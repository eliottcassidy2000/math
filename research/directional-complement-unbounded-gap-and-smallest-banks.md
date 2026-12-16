# Complementing all flags can change adaptive cost by an unbounded amount

With a limit on false alarms (0→1), no hidden ones, and one located erasure, the [eight-flag example](https://github.com/eliottcassidy2000/math/blob/a2f383059ef9bc18a156c0c5a67ddfeefe18f935/research/directional-flag-complement-same-pair-counts-different-adaptive-depth.md) shows that identical directed pair counts do not determine feedback depth. The gap is unbounded even with four worlds, all pairs equidistant, and the same number of physical flags.

Take a center and m rivals. Give each world j a private block of k distinct flags. In the **sparse** bank, world j is one exactly on its own block. Use the bitwise complement as the **dense** bank. The task is to decide center versus rival, not to name the rival. Allow k−1 false alarms, no hidden ones, and one located erasure. Every ordered pair of distinct worlds has exactly k positions of type 10 (and k of type 01), in either bank.

| Bank | Fixed reads | Adaptive reads |
|---|---:|---:|
| Sparse | (m+1)k | 2k+m−1 |
| Dense | (m+1)k | (m+1)k |

The adaptive polarity gap is **(m−1)(k−1)**. In particular the four-world eight-flag bank at m=3,k=2 can have depths **6 and 8**, rather than the earlier five and six.

## Proof

**Fixed.** Every center–rival pair must read all k slots of both named blocks. With k−1 false alarms, an orientation tolerates k−1 nonerased disagreements. If either block is missing one query, a single erasure in the other keeps the pair ambiguous. Taking the union of the pair requirements forces the full bank. This is the [two-orientation erasure criterion](https://github.com/eliottcassidy2000/math/blob/7cc07e27be3ec1eb72abe24e55b8d7e76f48e78c/research/gilbreath-shift-fifteen-genuine-recourse-directional-erasure-frontier.md).

**Dense lower bound.** Every nonerased zero resolves the center-versus-rivals decision, so the adversary can return only ones. World j is eliminated exactly when its entire block returns ones. Wait until a query would first finish the center block or finish the collection of all rival blocks. Erase that reply. The corresponding world is now never eliminated on the all-one path; the reader must finish the other side of the decision instead. This forces every slot to be queried. The fixed bank supplies the upper bound.

**Sparse upper bound.** First read the whole center block, stopping if a zero rules out the center. Without an erasure, k ones rule out all rivals. Otherwise they have each spent all k−1 false alarms, and the erasure has been used. Probe the rival blocks in order. A zero kills the current rival; the first one rules out every other rival, all already at their alarm limit. Finish just that block now, using at most k probes there, to decide center versus that rival. The worst case is k+m−1+k.

**Sparse lower bound.** Answer zero on the first m−1 rival blocks the reader visits (and on any subsequent reads in those blocks). Leave the last unvisited rival as the target. For the center block and that target's block answer one until the first of them would complete; erase its completing reply. Both worlds remain possible until the other block completes: the observed ones in each block have not yet overspent the opposing world's false-alarm allowance. Before the target is chosen, every unvisited rival is consistent with the same transcript, so the reader cannot avoid entering a last new block. The resulting path pays one read in each of the first m−1 rival blocks and all 2k reads in the two marked blocks.

## How small can such a counterexample be?

For one false alarm and one erasure, the smallest four-world complement counterexample preserving all directed pair counts has **six** flags. A gap of **two** first occurs at **seven**. If one also requires exactly two disagreements in each direction for *every* pair, the first counterexample has seven flags and the first gap of two has eight. These claims concern complement pairs with four distinct words, one distinguished center and three named rivals, and use the finite census below.

A complement preserves the full directed pair matrix exactly when all words have the same weight. Enumerating multisets of the 16 truth-column types therefore covers all possible examples. Constant columns count toward bank length but cannot improve depth. Each center–rival pair must have at least two disagreements per direction for these fault allowances, which also rules out lengths below four. The following counts identify a bank with its global complement but keep the rival names:

| Flags | Feasible balanced banks | Largest gap | Feasible with every pair count 2 | Largest such gap |
|---:|---:|---:|---:|---:|
| 4 | 0 | – | 0 | – |
| 5 | 1 | 0 | 0 | – |
| 6 | 19 | 1 | 1 | 0 |
| 7 | 107 | 2 | 5 | 1 |
| 8 | 455 | 2 | 12 | 2 |

For example the six-flag words are `111100, 010111, 110011, 001111` with the center first; the complement changes depth from six to five. The seven-flag words `1111100, 1101011, 1100111, 0011111` change it from seven to five. These are abstract readout banks, not arithmetic prime-packet claims.

```js
function census(N,uniform=false){
 const a=Array(16).fill(0),W=[0,0,0,0],cand=[];
 function depth(P,f=1,e=1){
   const L=P.length, M=new Map();
   function go(Z,R,E){
    if(R[0]<0||R.slice(1).every(x=>x<0))return 0;
    const k=Z+"|"+R.join()+"|"+E;if(M.has(k))return M.get(k);
    let best=Infinity, seen=0;
    for(let i=0;i<L;i++)if(Z>>i&1){const u=P[i];if(seen>>u&1)continue;seen|=1<<u;const z=Z^(1<<i);
     const Y=go(z,R.map((x,j)=>x<0?-1:(u>>j&1?x:x-1)),E);
     const O=go(z,R.map((x,j)=>u>>j&1?-1:x),E);
     best=Math.min(best,1+Math.max(Y,O,E?go(z,R,E-1):0));
    }
    M.set(k,best);return best;
   }
   return go((1<<L)-1,[f,f,f,f],e);
 }
 function visit(i,n){
  if(i===16){
   if(n||W.some(w=>w!==W[0]))return;
   const D=[1,2,3].map(j=>a.reduce((s,c,m)=>s+((m>>j&1)&&!(m&1)?c:0),0));if(D.some(d=>d<2))return;
   const code=a.join(""),dual=a.slice().reverse().join("");if(code>dual)return;
   const P=a.flatMap((c,j)=>Array(c).fill(j));
   if(Array.from({length:6},(_,k)=>[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]][k]).some(([i,j])=>P.every(m=>(m>>i&1)===(m>>j&1))))return;
   if(uniform&&Array.from({length:4},(_,i)=>i).some(i=>Array.from({length:4},(_,j)=>j).some(j=>i!==j&&P.filter(m=>(m>>i&1)&&!(m>>j&1)).length!==2)))return;cand.push([D,P]);return;
  }
  if(W.some(w=>w+ n<Math.max(...W)))return;
  for(let v=0;v<=n;v++){a[i]=v;for(let j=0;j<4;j++)if(i>>j&1)W[j]+=v;
   visit(i+1,n-v);for(let j=0;j<4;j++)if(i>>j&1)W[j]-=v;}
 }
 visit(0,N);
 let mx=0,best=[],hist={};for(const [D,P] of cand){
  const a=depth(P),b=depth(P.map(x=>15^x)),diff=Math.abs(a-b);hist[diff]=(hist[diff]??0)+1;
  if(diff>mx){mx=diff;best=[];}if(diff===mx&&diff&&best.length<8)best.push([P,D,a,b]);}
 return {N,n:cand.length,mx,best,hist};
}
for(const [uniform,counts,gaps] of [[false,[0,1,19,107,455],[0,0,1,2,2]],[true,[0,0,1,5,12],[0,0,0,1,2]]]){
 for(let n=4;n<=8;n++){const a=census(n,uniform);if(a.n!==counts[n-4]||a.mx!==gaps[n-4])throw Error('census');}
}

```
