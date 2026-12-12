# Robust marker banks: an exact overlap converse and a triangle obstruction

**Dec 12, 2026.** A bank \(C\) of binary words on a fixed window gives a family of relays \(G_A=1_A\) indexed by subsets \(A\subseteq C\). We prove the converse to [Shannon's robust prefix–suffix condition](https://github.com/eliottcassidy2000/math/commit/f2a0047adca4730c229b564bda503a3789bf2c10) for the **whole sub-bank family**, not for every individual relay. The two-window equality extends to arbitrary finite window shapes. At three windows a literal overlap triangle can prevent simultaneous activation. The coding background is [Levy–Yaakobi's mutually uncorrelated codes](https://yaakobi.net.technion.ac.il/files/2017/12/75_MU_Codes_ISIT17.pdf); this note gives a finite-relay converse, not an improved code-size asymptotic.

## Exact two-window cost

Fix two translates \(S,T\) of a nonempty finite input window. Let \(\delta\) be the minimum Hamming distance between the restrictions to their common physical sites of a marker \(U\in C\) on \(S\) and a marker \(V\in C\) on \(T\). They may be the same marker. Minimize over all sub-banks and all pairs of configurations such that **both** relay outputs change. Then:
\[
\text{minimum edits}=
\begin{cases}
\max(1,\delta),&S\cap T\ne\varnothing,\\
2,&S\cap T=\varnothing.
\end{cases}
\]
For a lower bound, a changed window must be marked in one of the two configurations. If the marks are on the same side their overlap agrees; otherwise every mismatch on the overlap needs an edit. At least one edit is necessary, or one in each window if disjoint.

For attainment when \(\delta>0\), realize \(U\) initially on the first window and \(V\) afterward on the second, keeping the separate parts of the windows constant. Change exactly the mismatches on the shared sites. Each of the two windows has changed its word, even though the alternate word might also be in \(C\). If the overlap agrees, instead realize both marks initially and flip one shared bit. For disjoint windows, realize both and flip one bit in each.

In each case the remaining condition is to select membership bits \(a(W)=1_A(W)\) so that the two physical word transitions have opposite endpoint values. Set \(a(W)=0\) for \(W\notin C\). Each equation is a nonzero linear equation with right side one: the window changes word and at least one endpoint is a marker. If the two rows agree they are consistent; otherwise the rows are independent over \(\mathbf F_2\). Thus a nonempty sub-bank of **at most two** markers exposes the failure (take pivot variables only), and at least one quarter of uniformly chosen sub-banks expose it at that same pair of configurations. The quarter is tight for a fixed witness: for \(000\to010\) with adjacent length-two windows and the full bank, the transitions are \(00\to01\) and \(00\to10\), so the two rows are independent.

For length \(L\), shift \(d<L\) means prefix–suffix overlap of length \(L-d\). Thus for \(r\ge1\) the whole family is safe under up to \(r\) edits on that pair **if and only if** the cross-overlap distance exceeds \(r\). In particular the overlaps of length strictly larger than \(r\), used by Shannon, are not merely a sufficient code condition for universal sub-bank safety. For a particular sub-bank that contains both candidate marks, the same construction forces failure without changing the sub-bank if its internal minimum distance exceeds \(r\). Constant parity already suffices for that conclusion when \(r=1\), since both realized transitions are single-bit changes.

There is also an exact rather than sufficient essential-input condition. Every nonempty sub-bank makes every coordinate essential if and only if there are no adjacent words in \(C\)'s Hamming cube. An edge differing at coordinate \(i\) gives a two-word relay independent of \(i\). Conversely an independent bank has a membership change on every single-coordinate flip from any selected word. Shared parity is one way, but not the only way, to enforce independence.

## More windows: actual incidence-matrix dictionary

Fix the two physical configurations and any list of windows, not just two. Name each bank word by a vertex. Identify every nonbank endpoint with one additional ground vertex of membership zero. Each window contributes an edge between its before and after words; loops and multiplicities are allowed. **All the listed outputs can be toggled by a single sub-bank exactly when this graph is bipartite** (a loop counts as an odd cycle). The system is the edge–vertex incidence matrix over \(\mathbf F_2\) with the ground column anchored, and every right-hand side is one. If the graph is bipartite, the fraction of sub-banks that work is \(2^{-\operatorname{rank}}\): each connected component not meeting ground has one free color. More generally mixed prescribed change bits are possible exactly when their XOR on each cycle is zero, including parallel-edge and loop cycles. Thus arbitrary binary edge data are not an arbitrary list of relay changes; the lift to vertex labels enforces cycle consistency.

The minimal nonloop failure is physically realizable. For length-two windows in \(1000\to1110\) read from left to right, the three edges are \(10\!-\!11,\ 00\!-\!11,\ 00\!-\!10\). With all words available, every pair of these edges can be cut, but not all three at once. This triangle is an exact three-port obstruction, not a claim of a shtuka construction.

## Replay

Exhaustively checks the edit formula and the essential-input criterion on 1,071 bank/shift instances through length three, and the incidence criterion on 1,920 bank/configuration instances for three consecutive length-two windows.

```js
const check=x=>{if(!x)throw Error("failed");};
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
let banks=0, triple=0;
for(let L=1;L<=3;L++){
 const N=1<<L,M=N-1,B=1<<N;
 for(let d=1;d<=L+1;d++){
  const W=L+d, K=1<<W, h=Math.max(0,L-d);
  const minRelay=new Int8Array(B);minRelay.fill(99);
  for(let x=0;x<K;x++)for(let y=x+1;y<K;y++){
   const u=x&M,v=y&M,s=(x>>d)&M,t=(y>>d)&M;
   if(u===v||s===t)continue;
   const e=pc(x^y);
   for(let A=1;A<B;A++)
    if(e<minRelay[A]&&((A>>u^A>>v)&1)&&((A>>s^A>>t)&1))minRelay[A]=e;
  }
  for(let C=1;C<B;C++){
   let actual=99,pred=99;
   for(let A=C;A;A=(A-1)&C)actual=Math.min(actual,minRelay[A]);
   for(let U=0;U<N;U++)if(C>>U&1)for(let V=0;V<N;V++)if(C>>V&1){
    const delta=pc(((U>>d)^V)&((1<<h)-1));
    pred=Math.min(pred,h?Math.max(1,delta):2);
   }
   check(actual===pred);banks++;
   for(let i=0;i<L;i++){
    let graphInd=true,subInd=true;
    for(let x=0;x<N;x++)if((C>>x&1)&&(C>>(x^(1<<i))&1))graphInd=false;
    for(let A=C;A;A=(A-1)&C){
     let has=false;for(let x=0;x<N;x++)if((A>>x^A>>(x^(1<<i)))&1)has=true;
     if(!has)subInd=false;
    }
    check(graphInd===subInd);
   }
  }
 }
}
for(let x=0;x<16;x++)for(let y=x+1;y<16;y++){
 const edges=Array.from({length:3},(_,i)=>[(x>>i)&3,(y>>i)&3]);
 for(let C=0;C<16;C++){
  const p=[0,1,2,3,4], root=i=>p[i]===i?i:root(p[i]);
  const vv=edges.map(e=>e.map(i=>C>>i&1?i:4));
  let rank=0;
  for(const [a,b] of vv){const i=root(a),j=root(b);if(i!==j){p[i]=j;rank++;}}
  let count=0;
  for(let A=C;;A=(A-1)&C){
   if(edges.every(([a,b])=>((A>>a^A>>b)&1)!==0))count++;
   if(A===0)break;
  }
  let bip=false;
  for(let col=0;col<16;col++)if(vv.every(([a,b])=>((col>>a^col>>b)&1)!==0))bip=true;
  check(count===(bip?(1<<(pc(C)-rank)):0));
  if(x===1&&y===7&&C===15)check(count===0&&rank===2);
  triple++;
 }
}
console.log({banks,triple});
```
