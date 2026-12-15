# Nine is sharp even for binary mod-four decoding on five labels

The [integral basis](https://github.com/eliottcassidy2000/math/blob/c1cd8ed93262121b51740a1fac1614615fbd63d5/research/tournament_rooted_seam_integral_basis_minimum_marked_reads_20261215.md) produces nine fixed queries. Exhausting the binary problem independently shows that **nine is minimal** to recover the full 15-seam mod-four equivalence class, and 2,520 distinct nine-read banks do so.

For each pair of labeled tournaments not equivalent under the full bank, mark the set E of seam positions at which the two reports agree modulo four. A bank fails iff it lies inside some such E. The downward-closure pass computes this for all 32,768 bank masks without running a separate decoder per mask. Skipping full-bank-equivalent pairs is essential: the 16 true converse collisions must remain possible. Enumeration is only for distinct fixed four-arc seams, not general probes, adaptive banks, noisy inputs, or an arbitrary tournament order.

Exact Node.js replay:
```js
function run(){const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.map(([a,b],k)=>((U.includes(a)&&V.includes(b))||(U.includes(b)&&V.includes(a)))?k:-1).filter(v=>v>=0));}
const A=[];for(let x=0;x<1024;x++){const q=S.map(r=>r.reduce((s,j)=>s+(x>>j&1),0));A.push(q);}
const M=1<<15;const bad=new Uint8Array(M);for(let x=0;x<1024;x++)for(let y=x+1;y<1024;y++){let eq=0;for(let j=0;j<15;j++)if((A[x][j]-A[y][j])%4===0)eq|=1<<j;if(eq!==M-1)bad[eq]=1;}
for(let j=0;j<15;j++)for(let m=0;m<M;m++)if(!(m>>j&1))bad[m]|=bad[m|1<<j];
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};let least=16,banks=0,first=0;for(let m=0;m<M;m++)if(!bad[m]){let k=pc(m);if(k<least){least=k;banks=0;first=m;}if(k===least)banks++;}
return {least,banks,first,firstSeams:S.map((r,j)=>[j,r.map(k=>E[k].join(""))]).filter(([j])=>first>>j&1)};
}
console.log(run());
```
