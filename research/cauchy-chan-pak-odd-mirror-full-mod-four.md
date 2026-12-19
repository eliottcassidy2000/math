# The full mod-four bit of an odd self-converse tournament

The middle vertex in [Weil's odd-order lift](https://github.com/eliottcassidy2000/math/blob/75a1138d35213dd31a4f918455e5429e89238dcd/research/weil-chan-pak-one-reversed-mirror-pair.md) does more than permit a counterexample to the even-order residue obstruction. For **every** owner tournament, it gives an exact affine formula for the *full* Hamilton-path count modulo four, independent of all cross-pair signs.

Let T have an involutive anti-automorphism α with one fixed vertex c and m≥1 other pairs. Let U be its [owner tournament](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md). For pair v, let c_v be the representative bit that gives an arc from c to that representative, and s_v the bit that gives an arc from that representative to its partner. Let P_v be the number of nonempty directed simple paths in U starting at v, counting the singleton path. Then

    h(T) ≡ 1 + 2 Σ_v [c_v=s_v] P_v  (mod 4).

In particular, an odd number of v have P_v odd. For any fixed owner, cross signs, and middle-vertex arcs, exactly half the seam-switch settings give h(T)≡3 (mod 4), and half give 1. One can toggle a single named seam with odd P_v to reach the other residue. The even self-converse obstruction is therefore removed in a precise controllable way, not just in a finite example. This does not show that all target values in either residue are realized.

## Proof

By the [Grinberg–Stanley mod-four formula](https://arxiv.org/html/2307.05569#S7), h(T) is 1 plus twice the number of odd directed cycles, modulo four. Pair those cycles by mirror-and-reversal. A fixed odd cycle must contain the unique fixed vertex c. Written starting at c, it consists of an ordered nonempty list of pair representatives and then the forced reversed mirrored list, returning to c. Its first and last representative are tested by c_v and s_v respectively. The consecutive representative arcs each test their owner bit.

For a fixed pair order of length k, the number of sign assignments is even unless every bit was tested and the tests agree. Mark a consecutive edge L if its earlier endpoint owns it, R otherwise. An interior vertex is untested exactly at an L-to-R change. Thus an odd contribution requires a word R…R L…L; it has one doubled vertex (the pivot where the two directed branches begin), since there are k+1 tests. If both branches have positive length, exchange the branches, reversing which branch is traversed first. The doubled pivot's two required bits are both complemented by this interchange, preserving agreement. All other bits are tested once, so the two orders have the same parity and cancel.

For a nonsingleton U-path starting at v, its forward order and reversed order are the two cases with an endpoint pivot. If its first outgoing edge in U requires bit x at v, the forward order contributes parity [c_v=x] and the reversed order contributes [s_v=1−x]. Their sum modulo two is [c_v=s_v], independently of x. For a singleton order the two tests directly give [c_v=s_v]. Summing yields the formula.

Finally Σ_v P_v counts all directed simple paths, also equal to Σ_(nonempty S⊆V(U)) h(U[S]). Each term is odd by Rédei's theorem and there are 2^m−1 terms, an odd number. Thus the affine seam functional is never constant.

## Direct replay

The following checks the full count modulo four by ordinary subset path DP on 600 sampled odd self-converse boards, not by the folded-cycle derivation.

```js
function check(m,t){
 const r=t=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%t;};
 for(let it=0;it<t;it++){
  let U=Array.from({length:m},()=>Array(m).fill(0)),b=Array.from({length:m},()=>Array(m).fill(0)),C=[],D=[];
  for(let i=0;i<m;i++){C[i]=r(3)&1;D[i]=r(5)&1;for(let j=i+1;j<m;j++){U[i][j]=r(7)&1;U[j][i]=1-U[i][j];b[i][j]=b[j][i]=r(11)&1;}}
  const n=2*m+1,cen=2*m,arc=(x,y)=>{
   if(x===y)return false;
   if(x===cen)return (y&1)===C[y>>1];
   if(y===cen)return (x&1)!==C[x>>1];
   const i=x>>1,j=y>>1;
   if(i===j)return (x&1)===D[i];
   return U[i][j]?(x&1)===b[i][j]:(y&1)!==b[i][j];
  };
  const N=1<<n,F=new Uint8Array(N*n);
  for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
  for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(F[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&arc(i,j))F[(s|1<<j)*n+j]=(F[(s|1<<j)*n+j]+F[s*n+i])&3;
  const H=F.slice((N-1)*n).reduce((s,v)=>s+v,0)&3;
  function parity(v,S){let a=1;for(let j=0;j<m;j++)if((S>>j&1)&&U[v][j])a^=parity(j,S^(1<<j));return a;}
  let e=0;for(let i=0;i<m;i++)if(C[i]===D[i])e^=parity(i,((1<<m)-1)^(1<<i));
  if(H!==1+2*e)throw Error([m,it,H,e]);
 }
}
let seed=17;for(let m=1;m<=6;m++)check(m,100);
```
