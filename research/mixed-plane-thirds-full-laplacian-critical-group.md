# The full thirds cancellation graph has sixteen critical-group prime parts

This is the **Laplacian** critical group of the full 13,824-point generic thirds cancellation graph. It is distinct from [Fermat's adjacency Smith group](https://github.com/eliottcassidy2000/math/commit/971f9994ba5854dbe09728e15de906c40c22f62f) and [the critical group of one 432-point sparse component](https://github.com/eliottcassidy2000/math/blob/a8c70d8026289d96c82ef29852d7835da08e96b3/research/mixed-plane-thirds-sparse-spectrum-and-critical-group.md).

| Prime(s) | Positive valuation : multiplicity, for each prime |
|---|---|
| 2 | 1:162, 3:1, 4:186, 5:770, 7:2, 8:128, 10:30 |
| 3 | 1:1792, 2:1216, 3:1120, 4:1759, 5:385, 6:256, 7:127 |
| 5 | 4:6144 |
| 7 | 1:1923 |
| 11, 19, 89 | 1:1920 |
| 13, 313 | 1:896 |
| 17, 23, 37 | 1:640 |
| 79 | 1:349 |
| 103 | 1:348 |
| 199 | 1:4 |
| 337 | 1:32 |

There are no other prime parts. The (199)-part comes entirely from the partner-block quotient, whereas the large (5^4)-part comes from the old zero modes of adjacency. These are different mechanisms.

## Small cores at 2 and 3

Let R be the sparse-component adjacency and D the partner dense block confined to one component. The full adjacency is `I₃₂⊗R+J₃₂⊗D`. The integral basis used in the linked adjacency proof applies to a scalar shift as well. Set (L_0=1875I-R) and (L_1=L_0-32D). The full Laplacian is integrally equivalent to 30 copies of (L_0) and one core
```
[ L₁   0 ]
[ −D   L₀].
```
Over an odd localization it instead splits into 31 copies of (L_0) and one (L_1). Do not omit −D at 2. Exact elimination modulo (2^{14}) and (3^{10}) gives the counts above. There are 13,823 finite pivots in either case, and their valuations sum to 6,097 and 18,970 respectively, agreeing with the matrix-tree theorem applied to the exact full adjacency spectrum. This rules out hidden pivots beyond the modulus.

## All other primes from the typed quotient

Outside 2 and 3, averaging in each 54-site orientation cell of each sparse component splits the lattice. The operator D vanishes on the zero-sum side. When one nonzero eigenvalue of (L_0) is divisible by p and the others are units, the associated rational spectral projector is p-integral: every difference in its denominator is a unit. The complementary block contributes no torsion. Factoring the eleven shifted sparse eigenvalues shows that every (p>3) dividing their product is of this one-band kind.

It is convenient to start from 32 copies of those (L_0) bands. The eight global orientation-constant directions have old eigenvalues 1728, (1896) three times and (1854) four times. Replace them by 0, 168 three times and 3582 four times. For (p>3), this subtracts three 79 factors and four 103 factors and adds three 7 factors and four 199 factors. The block-average denominator, and the further split of its eight-dimensional quotient by partner sign and overall sum, are p-units. The table follows without any large-prime elimination on the full graph.

## Archive connections

- [Local Smith-jet barcodes](https://github.com/eliottcassidy2000/math/commit/e108d0011586d7f3c92898547bc273a1c4e38bb6/01-canon/theorems/THM-2960-local-smith-jet-fitting-barcode-and-negative-depth-chamber-atlas.md) suggested tracking all digits rather than just mod-p ranks; this is what separates the skipped and occupied depths in the 2-part.
- [Symplectic gluing tests](https://github.com/eliottcassidy2000/math/commit/84a9e06e08d915e8d42449b82dd16b0038718a73) suggested retaining the one off-diagonal coupling even when a rational decomposition ignores it.
- [Bernoulli denominator inclusions](https://github.com/eliottcassidy2000/math/commit/b7c7bb4edd4069d4e4ec1b74951b2d8ebd4de481) suggested accounting for each exceptional prime by the exact local factor in which it can occur. The prime 199 appears in the new quotient only. This is finite graph arithmetic, not an absolute shtuka.

## Replay of the two small primes

Copy `component()` from [the sparse Laplacian replay](https://github.com/eliottcassidy2000/math/blob/a8c70d8026289d96c82ef29852d7835da08e96b3/research/mixed-plane-thirds-sparse-spectrum-and-critical-group.md), changing its final `return adj;` to `return [adj,queue.map(w=>[w.triple,mark(w)])];`. Append:
```js
const input=component();
function smith(B,p,e){
 const n=B.length;let m=p**e,r=0;
 const A=B.map(v=>Int32Array.from(v,x=>(x%m+m)%m));
 function inverse(a,m){let b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1)throw Error("inverse");return (x%m+m)%m;}
 const count=[];
 for(let e0=0;e0<e&&r<n;e0++){
  const init=r;
  for(let k=0;k<n;k++){
   let i=r;while(i<n&&A[i][k]%p===0)i++;
   if(i===n)continue;
   [A[i],A[r]]=[A[r],A[i]];
   const w=A[r],z=inverse(w[k],m);
   for(let j=0;j<n;j++)if(w[j])w[j]=(w[j]*z)%m;
   for(let t=r+1;t<n;t++){
    const v=A[t],z=v[k];if(z)for(let j=0;j<n;j++)if(w[j]){
     const u=v[j]-(z*w[j]%m);v[j]=u<0?u+m:u;
    }
   }
   r++;
  }
  count.push(r-init);m/=p;
  for(let i=r;i<n;i++)for(let j=0;j<n;j++){if(A[i][j]%p)throw Error("elimination");A[i][j]/=p;}
 }
 return [count,r];
}
const [adj,labels]=input, n=adj.length;
const L0=adj.map((r,i)=>{const a=new Int32Array(n);a[i]=1875;for(const j of r)a[j]=-1;return a;});
const D=labels.map(([t,m])=>Int32Array.from(labels,([u,v])=>+(t===u&&m!==v)));
const L1=L0.map((r,i)=>r.map((x,j)=>x-32*D[i][j]));
const core=L1.map(r=>[...r,...Array(n).fill(0)]).concat(L0.map((r,i)=>[...D[i].map(x=>-x),...r]));
const jobs=[[2,14,L0],[2,14,core],[3,10,L0],[3,10,L1]];
const v=jobs.map(([p,k,m])=>smith(m,p,k));
if(JSON.stringify(v)!=="[[[392,5,0,0,6,24,0,0,4,0,1],432],[[784,12,0,1,6,50,0,2,8,0,0,0,0,0],863],[[224,56,38,35,55,12,8,4],432],[[224,56,38,35,54,13,8,3,0,0],431]]")throw Error("pivots");
const totals=[[30,0,1],[31,2,3]].map(([k,i,j])=>Array.from({length:Math.max(v[i][0].length,v[j][0].length)},(_,p)=>k*(v[i][0][p]||0)+(v[j][0][p]||0)));
for(const [i,t] of totals.entries()){
 if(t.reduce((s,x)=>s+x,0)!==13823||t.reduce((s,x,k)=>s+x*k,0)!==[6097,18970][i])throw Error("tree check");
}
console.log(totals);

```
