# Rule 30: a second jump reads an ordered parity

This extends [Fermat's rim spacing lemma](./fermat-rule30-moving-edge-no-consecutive-unit-jumps.md) for the public single-live-cell orbit. Nothing here concerns the fixed central column.

For even dyadic T let j=s(T). Write B_t=R_{j-1}(t), C_t=R_j(t), D_t=R_{j+1}(t). Write a matching half-phase difference as delta. Then delta C=1 and

    delta D(t)=D_T+(t mod 2)+sum_{u<t} B_u       [all arithmetic in F2].

This follows by accumulating the first-jump drive 1+B_t starting from D_0=0. For the next column the difference of the two driving ORs is

    OR(D_t+delta D(t), C_t+1)+OR(D_t,C_t)
      = 1+D_t+delta D(t) C_t.

The initial value cancels when summing the two half-block drives; the T constant terms vanish. Therefore the first two bits after the returning prefix at time 2T are precisely

    U = sum B_t,
    V = sum D_t + D_T sum C_t + sum_(t odd) C_t + sum_(u<t) B_u C_t.

Jump one is U=1. Jump exactly two is U=0,V=1. Both zero means a longer jump.

## Same marginal reads, different jumps

The two actual horizons T=4 and T=2048 have equal parity vectors (0,0,1,1) on j-2,j-1,j,j+1. Both also have D_T=0 and sum of C_t on odd t equal to zero. The ordered parity sum_(u<t) B_u C_t equals 0 at T=4 and 1 at T=2048, and the jumps are respectively 2 and 5. Thus ordinary occupations modulo two, even with the indicated endpoint and odd-phase reading, cannot replace this extra cross term. No full phase word is needed: one running parity for B and one for the cross term suffice.

The cross term is the strictly triangular bilinear form B^t U C (U being the upper unit-off-diagonal order mask, with every strict upper entry 1). Reversing the phase order trades it for the opposite triangle, as in the tournament matrix dictionary, but the triangles are not interchangeable on this orbit. The single-branch response versus two-branch response distinction also matches the named-fork broadcast calculations; the transfer is an analogy, not an argument about random observations.

## Replay
```js
const W=64,S=new Uint8Array(W),h=[];S[0]=1;
for(let t=0;t<=8192;t++){
 h.push(S.slice());for(let j=W-1;j>0;j--)S[j]^=S[j-1]|(S[j-2]??0);
}
const s=t=>h[t].findIndex((x,j)=>x!==(j===0?1:0));
const rows=[];
for(let T=2;2*T<=8192;T*=2){
 const j=s(T);let p=[0,0,0,0],z=0,odd=0,cross=0;
 for(let t=0;t<T;t++){
  for(let k=0;k<4;k++) p[k]^=h[t][j-2+k];
  const B=h[t][j-1],C=h[t][j];
  cross^=z&C;odd^=(t&1)&C;z^=B;
 }
 const D=h[T][j+1],V=p[3]^(D&p[2])^odd^cross;
 if(h[2*T][j+1]!==z||h[2*T][j+2]!==V)throw Error(T);
 rows.push([T,s(2*T)-j,p.join(''),D,odd,cross]);
}
for(const a of [[4,2,'0011',0,0,0],[2048,5,'0011',0,0,1]])
 if(!rows.some(r=>r.join()===a.join()))throw Error(a);
```
