# A strong host does not increase the nonzero K5 endpoint border

[Euclid's minimum-border classification](https://github.com/eliottcassidy2000/math/blob/e0ae410211a103b27df900298cb2f70c94d0ac8e/research/euclid-chan-pak-endpoint-register-minimum-border.md) does not impose strong connectivity. For every fixed labeled five-vertex core, **all 1,023 nonzero adjusted endpoint registers reach the same minimum even when the entire host must be strongly connected**. The 155 size-two and 420 size-three registers still admit transitive public borders. The 448 remaining registers attain a strong host using the same nontransitive four-vertex public border from [Hadamard's rank construction](https://github.com/eliottcassidy2000/math/blob/b93536044b4b3c4314df388b2863235cc4747039/research/hadamard-chan-pak-single-probe-endpoint-rank.md). The adjusted zero register is the only surcharge: it needs one public vertex if the core is not strong, and none if it is.

## Finite reduction

The adjusted top coefficient register is independent of the fixed directions within the core. For public path-parity matrix K, count odd-length simple paths (core size five); if X_i is the outgoing core-to-public incidence row, the register is X_i (K+K^T) X_j^T + (K1)·(X_i+X_j) over F₂. With up to three public vertices the odd paths are individual arcs. With the named four-vertex border of outgoing masks [8,1,3,6], paths of length three must be included too; this gives K row masks [10,5,9,7].

For strong connectivity, the core can be compressed to its ordered strongly connected components. All arcs between successive components go forward, and arcs to the public vertices see the component once an endpoint is reached. A five-vertex tournament has no size-two strong component, so the complete list of possible size compositions is
`1+1+1+1+1, 3+1+1, 1+3+1, 1+1+3, 4+1, 1+4, 5`.
Checking one core per composition suffices: relabel any fixed core to match that composition, run the construction for its permuted register, then undo the relabeling. This is reachability equivalence, not isomorphism of the internal core.

For each composition enumerate every choice of cross arcs on zero through three public vertices with transitive public orientation, and record the smallest successful size. At four public vertices use the single named nontransitive border and read the cross masks in increasing order; all remaining registers are reached within 198,831 masks. The source's unconstrained minima supply the lower bound, unless the border is empty and the core is not strong. In the latter case the zero mark can also be filled directly: put the new vertex between the sink and source components along a return, which makes a directed cycle of the condensation; K is zero on a one-vertex border.

This preserves the adjusted highest-degree mark. It neither preserves a full Hamilton count nor realizes arbitrary prescribed counts. The high-rank case here does not analyze the minimum with a fully transitive five-vertex public border.

```js

const n=5, parts=[[1,1,1,1,1],[3,1,1],[1,3,1],[1,1,3],[4,1],[1,4],[5]];
const pairs=N=>Array.from({length:N},(_,i)=>Array.from({length:N-i-1},(_,u)=>[i,i+1+u])).flat();
function build(spec) {
 let g=Array(n).fill(0),lo=0;
 for(const k of spec){for(let a=lo;a<lo+k;a++)for(let b=lo+k;b<n;b++)g[a]|=1<<b;
 if(k>=3)for(let a=lo;a<lo+k;a++)for(let b=a+1;b<lo+k;b++) {
  if(a===lo&&b===lo+k-1)g[b]|=1<<a;else g[a]|=1<<b;
 }lo+=k;
 }return g;
}
const cores=parts.map(build);
function st(g,N){
 const all=(1<<N)-1;let fw=1,bw=1;
 for(let z=0;z<N;z++){let f=fw,b=bw;for(let i=0;i<N;i++){if(f>>i&1)fw|=g[i];if(g[i]&b)bw|=1<<i;}if(f===fw&&b===bw)break;}
 return fw===all&&bw===all;
}
const out=parts.map(()=>new Int8Array(1024).fill(-1)), ordinary=new Int8Array(1024).fill(-1);
const witnesses=parts.map(()=>Array(1024));
for(let b=0;b<=3;b++){
 const N=n+b, mask=(1<<b)-1,BP=pairs(b);
 for(let t=0;t<1<<BP.length;t++){
  const U=new Int8Array(b),V=new Int8Array(b);
  for(let j=0;j<BP.length;j++){let [a,k]=BP[j];if(!(t>>j&1))[a,k]=[k,a];U[a]|=1<<k;V[k]|=1<<a;}
  if(b===3&&[...U].every(z=>z!==0))continue;
  const bil=Array.from({length:1<<b},()=>Array(1<<b).fill(0));
  const wt=x=>{let a=0;for(;x;x&=x-1)a^=1;return a;};
  for(let x=0;x<=mask;x++)for(let y=0;y<=mask;y++)for(let i=0;i<b;i++){
   bil[x][y]^=(wt((U[i]^V[i])&y)&(x>>i&1))^(wt(U[i])&(x>>i&1^y>>i&1));
  }
  for(let q=0;q<1<<(n*b);q++){
   const X=Array.from({length:n},(_,i)=>q>>(b*i)&mask);
   let D=0;for(const [j,[u,v]] of pairs(n).entries())D|=bil[X[u]][X[v]]<<j;
   if(ordinary[D]<0)ordinary[D]=b;
   for(let k=0;k<cores.length;k++)if(out[k][D]<0){
    const g=Array.from({length:N},(_,i)=>i<n?cores[k][i]|(X[i]<<n):U[i-n]<<n);
    for(let i=0;i<n;i++)for(let j=0;j<b;j++)if(!(X[i]>>j&1))g[n+j]|=1<<i;
    if(st(g,N)){out[k][D]=b;witnesses[k][D]=[b,t,q];}
   }
  }
 }
}


const b=4,N=n+b,mask=15;
const pub=[8,1,3,6],K=Array(b).fill(0);
for(let a=0;a<b;a++)for(let c=0;c<b;c++)if(pub[a]>>c&1){
 K[a]^=1<<c;
 for(let d=0;d<b;d++)if(d!==a&&(pub[c]>>d&1))
  for(let e=0;e<b;e++)if(e!==a&&e!==c&&(pub[d]>>e&1))K[a]^=1<<e;
}
const wt=x=>{let a=0;for(;x;x&=x-1)a^=1;return a;};
const bil=Array.from({length:16},()=>Array(16).fill(0));
for(let x=0;x<16;x++)for(let y=0;y<16;y++)for(let i=0;i<4;i++)
 bil[x][y]^=(wt(K[i]&y)&(x>>i&1))^(wt(K[i]&x)&(y>>i&1))^(wt(K[i])&(x>>i&1^y>>i&1));
const final=out.map(a=>Int8Array.from(a)), need=final.map(x=>x.filter(v=>v<0).length), edges=pairs(5);let visits=0;
for(let q=0;q<1<<(n*b);q++){
 visits++;
 const X=Array.from({length:n},(_,i)=>q>>(b*i)&mask);
 let D=0;for(const [j,[u,v]] of edges.entries())D|=bil[X[u]][X[v]]<<j;
 for(let k=0;k<cores.length;k++)if(final[k][D]<0){
   const g=Array.from({length:N},(_,i)=>i<n?cores[k][i]|(X[i]<<n):pub[i-n]<<n);
   for(let i=0;i<n;i++)for(let j=0;j<b;j++)if(!(X[i]>>j&1))g[n+j]|=1<<i;
   if(st(g,N)){final[k][D]=b;need[k]--;}
 }
 if(need.every(x=>x===0))break;
}
if(need.some(x=>x!==0))throw Error("highest border not strong");
const F=final.map(a=>[0,1,2,3,4].map(k=>a.filter(v=>v===k).length));if(visits!==198831||F.slice(0,6).some(x=>x.join()!=="0,1,155,420,448")||F[6].join()!=="1,0,155,420,448")throw Error("distribution");
console.log({K,visits,F});

```
