# The five-prime wheel has a persistent orange tape at cap thirteen

For the half-gap wheel modulo 15,015, the smallest cap admitting an infinite **constant-parity** tape is **13**. At cap 12 the even and odd graphs are acyclic, with maximum path lengths 252 and 1,367. At cap 13 an all-odd tape has a period of 3,681 gaps whose sum is 15,015; its folded row has an entry at least two at every positive depth, and its left edge has such an entry at infinitely many depths. This extends the [two smaller wheel examples](https://github.com/eliottcassidy2000/math/blob/b59aa7daa9491d972150bb42d6fc1adc9d72eada/research/gilbreath-larger-wheel-persistent-orange-parity-cycles.md). It is distinct from the [first failure of fixed-window recognition at cap eleven](https://github.com/eliottcassidy2000/math/blob/6366c5390a73d6f0027b5b14eaf31b938f61e9b8/research/gilbreath-mod15015-locality-width-2801-and-cap-eleven.md). Mixed-parity cooling at caps below thirteen and the actual prime problem are not decided here.

Nodes of the graph are unit residues; an allowed gap advances the residue. An infinite path on the finite graph requires a cycle. Kahn's topological sweep certifies acyclicity at cap twelve in each color; propagating longest path lengths during the same sweep gives the two exact bounds. At cap thirteen, integer backtracking between 1 and 15,016, only through units, gives the odd winding cycle. It includes different residues of gaps modulo four, so the initial binary word b=(gap−1)/2 mod 2 is nonconstant.

After the first absolute difference, rows are all even. Dividing by two and reducing modulo two gives the binary difference operator D=1+shift, starting at Db. In the odd cyclic length, the constant vector is the only nonzero kernel vector of D and is not in the even-sum subspace. Hence D permutes the even-sum subspace and Db stays nonzero forever. A spatial rotation puts a nonzero bit at the left edge, and a finite permutation orbit returns to it infinitely often. This proves persistence, without computing the binary time period.

```js
const P=[3,5,7,11,13],M=15015,U=Uint8Array.from({length:M},(_,i)=>+P.every(p=>i%p)),N=U.reduce((a,b)=>a+b,0);
function dag(H,j){
 const d=new Int16Array(M),len=new Int32Array(M),q=[];
 for(let x=0;x<M;x++)if(U[x])for(let h=j||2;h<=H;h+=2)if(U[(x+h)%M])d[(x+h)%M]++;
 for(let x=0;x<M;x++)if(U[x]&&!d[x])q.push(x);
 let L=0;for(let i=0;i<q.length;i++){const x=q[i];L=Math.max(L,len[x]);for(let h=j||2;h<=H;h+=2){const y=(x+h)%M;if(!U[y])continue;len[y]=Math.max(len[y],len[x]+1);if(!--d[y])q.push(y);}}
 return q.length===N?L:null;
}
function cycle(H){const a=new Uint8Array(M+2);a[1]=255;for(let x=2;x<=M+1;x++)if(U[x%M])for(let h=1;h<=H;h+=2)if(x>h&&a[x-h]){a[x]=h;break;}
 if(!a[M+1])return null;const w=[];for(let x=M+1;x>1;){const h=a[x];w.push(h);x-=h;}return w.reverse();
}
const rec=[];for(let H=8;H<=16;H++){const w=cycle(H);rec.push([H,dag(H,0),dag(H,1),w&&[w.length,[...new Set(w)],w.reduce((a,b)=>a+b,0)]]);if(w)break;}
if(JSON.stringify(rec)!==JSON.stringify([
 [8,41,118,null],[9,41,945,null],[10,106,945,null],
 [11,106,1367,null],[12,252,1367,null],
 [13,252,null,[3681,[7,11,13,5,1,3,9],15015]]
]))throw Error("cap certificate");
const w=cycle(13);let x=1;
if(w.some(h=>!(h%2)||h>13||!U[(x+=h)%M])||
   x!==M+1||new Set(w.map(h=>h%4)).size!==2||w.length%2!==1)
 throw Error("odd winding certificate");
```
