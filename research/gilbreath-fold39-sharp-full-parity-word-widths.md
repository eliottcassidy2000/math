# A common deletion mask realizes every fold-39 parity word up to a sharp width

The [twelve-cell constant-parity census](https://github.com/eliottcassidy2000/math/blob/831b9fc8a14b9d258f74fc2ba8d42e3dfb1b1d84/research/gilbreath-fold39-exact-twelve-cell-parity-run-density.md) asks when the all-even or all-odd word is possible. Counting the whole alphabet gives a different threshold. On the 7# wheel, with 0, 1, 2, 3, 4 deletions, the greatest width whose *entire binary alphabet* occurs is **2, 5, 10, 13, 16** respectively. These are parity words of half-gap entries at fold 39. The same deletion set is used by all entries in any one word.

| Deletions | Last complete width | Words missing at the very next width |
|---:|---:|---:|
| 0 | 2 | 1 |
| 1 | 5 | 1 |
| 2 | 10 | 9 |
| 3 | 13 | 12 |
| 4 | 16 | 20 |

For width 12, three deletions realize all 4,096 words; two already realize 3,905. In the minimal board the rarest width-13 word at three deletions has only two marked witnesses. The rarest width-16 word at four deletions has nine. These are exact counts with phase marked, not independence or asymptotic claims.

## Shared-survivor transfer

Let X_i be the i-th surviving half-coordinate, with X_0 retained. Absolute difference is addition modulo 2. Starting from the half-gaps adds one more difference, so fold 39 bit k is the XOR of ranks k,k+8,k+32,k+40, the four odd positions in row 40 of Pascal's triangle. Pack these into one m-bit mask M_i per survivor rank i. Processing physical site j with d earlier deletions, a retained odd site contributes M_(j−d); a deletion increments d, adding no parity. This gives a transfer on (deletion count, packed parity word), retaining the shared mask exactly.

For m bits and D deletions take slots 1 through 39+m+D after the marked anchor. The last required survivor has index 39+m. This board suffices, and any pattern arising with fewer deletions can be reproduced at exactly D by putting spare deletions after that last survivor. Completeness is monotone in width by projection onto the leading shorter word. Thus checking a complete width and one incomplete successor proves the sharp cutoff. A second implementation handles a fixed small number of deletions by XORing intervals between deletion slots using prefix XOR arrays, independently checking supports.

## Replay

```js

function direct(m,D) {
 const W=Array.from({length:209},(_,i)=>i+1).filter(t=>![2,3,5,7].some(p=>t%p===0));
 const M=2**m,R=39+m,L=R+D, mask=new Int32Array(R+1);
 for(let k=0;k<m;k++)for(let j=0;j<=40;j++)if((j&40)===j)mask[k+j]|=1<<k;
 const hist=new Uint32Array(M);
 for(let s=0;s<48;s++){
   const pre=Array.from({length:D+1},(_,d)=>{const P=new Int32Array(L+2);for(let j=0;j<=L;j++){const odd=((W[(s+j)%48]+210*Math.floor((s+j)/48)-1)/2)&1;P[j+1]=P[j]^(odd&&(j-d>=0)&&(j-d<=R)?mask[j-d]:0);}return P;});
   function go(a,n,m){const P=pre[n];if(n===D){hist[m^P[L+1]^P[a]]++;return;}
    for(let j=a;j<=L-(D-n)+1;j++)go(j+1,n+1,m^P[j]^P[a]);}
   go(1,0,pre[0][1]);
 }
 let R0=0, min=Infinity,z=-1;for(let x=0;x<M;x++){if(hist[x]){R0++;min=Math.min(min,hist[x]);}else if(z<0)z=x;}
 return [m,D,R0,min,z,hist[0],hist[M-1]];
}

function joint(m,D) {
 const W=Array.from({length:209},(_,i)=>i+1).filter(t=>![2,3,5,7].some(p=>t%p===0));
 const M=2**m,R=39+m,L=R+D, mask=new Int32Array(R+1);
 for(let k=0;k<m;k++)for(let j=0;j<=40;j++)if((j&40)===j)mask[k+j]|=1<<k;
 const totals=Array.from({length:D+1},()=>new Float64Array(M));
 for(let s=0;s<48;s++){
 let A=Array.from({length:D+1},()=>new Float64Array(M));
 if(((W[s]-1)/2)&1)A[0][mask[0]]=1;else A[0][0]=1;
 for(let j=1;j<=L;j++){
  const odd=((W[(s+j)%48]+210*Math.floor((s+j)/48)-1)/2)&1;
  for(let d=Math.min(j,D);d>=0;d--){
   const S=A[d], pr=d?A[d-1]:null, flip=j-d<=R&&odd?mask[j-d]:0;
   if(flip){for(let x=0;x<M;x++)if((x^flip)>x){let z=S[x];S[x]=S[x^flip];S[x^flip]=z;}}
   if(pr)for(let x=0;x<M;x++)S[x]+=pr[x];
  }
 }
 for(let d=0;d<=D;d++)for(let x=0;x<M;x++)totals[d][x]+=A[d][x];
 }
 return totals;
}
const rows=[[0,2,1],[1,5,1],[2,10,9],[3,13,12],[4,16,20]];
for(const [d,m,holes] of rows){
 if(direct(m,d)[2]!==2**m||direct(m+1,d)[2]!==2**(m+1)-holes)throw Error('width');
}
const A=joint(12,7);
if(String(A.map(r=>r.filter(x=>x>0).length))!=='46,949,3905,4096,4096,4096,4096,4096')throw Error('support');
if(String([A[2][0],A[2][4095],A[3][4095]])!=='4,0,250')throw Error('constant words');
```

This rules out any parity-only argument that excludes a width-13 word after three deletions, in this sieve model. It does not reconstruct integer magnitudes or establish anything about the leading prime-2 wall.
