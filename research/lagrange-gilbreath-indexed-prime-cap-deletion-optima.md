# Indexed parity lowers the exact trusted-prime budget under erasures

**PROVED within the indexed parity-and-span edge model**, **FINITE-EXACT** on the eight specified million-gap segments. Glue [Weil's lexicographic trusted-cover optimizer](https://github.com/eliottcassidy2000/math/blob/50aa69615dbe6003be63637025451e4061f99476/research/weil-gilbreath-lexicographic-trusted-prime-cap-witnesses.md) to [the indexed parity-credit cover](https://github.com/eliottcassidy2000/math/blob/fd2071741c7c406141f4c4f35286e979a8360f56/research/lagrange-gilbreath-indexed-parity-credit-cap-witness-cover.md). The invariant is a cap on the span after paying the unavoidable minimum half-gap at each named index. This does not give a lower cost for the unindexed model.

Assume correct parity tape and certified ranks for retained prime witnesses, with segment endpoints trusted. Only optional interior **primality witness checks** are erased; rank/parity correctness is not itself part of this fault model. For fixed cap B, put R_i equal to the farthest index j reachable from i satisfying E(i,j)+max m_k<=B over enclosed sites. This reach is nondecreasing by the subinterval principle. The usual raw-span rule is an alternate admissibility relation with the same monotone reach.

For e erased optional checks, each window (i,R_i] not reaching the next trusted anchor needs at least e+1 selected optional primes. Otherwise deleting them exposes a forbidden jump: the surviving witness just before the gap is at or before i, and its reach is at most R_i. Conversely, the demand ensures a reachable next verified prime for every witness. Thus any window containing at most e available interior points has to contain a trusted point. This proves that the ordered trusted-anchor graph and rightmost interval multicover apply with the new reach. Among trusted sets of minimum size, every trusted location lies in the union of scarce windows; a point outside is dispensable by taking the full optional bank. Lexicographic shortest path then minimizes total reads at the minimum trusted count. The implementation reuses multicover work across consecutive candidate right anchors: as b grows from a fixed trusted a, only newly activated constraints R_i<b are processed.

The totals include one right anchor per segment. If the eight right anchors are preverified, subtract eight from either total, with no change to trusted interior counts.

| Missing optional checks | Earlier trusted interior | Indexed trusted interior | Earlier total | Indexed total |
|---:|---:|---:|---:|---:|
| 1 | 118 | 88 | 241,511 | 202,726 |
| 2 | 777 | 548 | 365,034 | 306,513 |
| 3 | 3,027 | 1,855 | 487,664 | 410,220 |

For example, the two-erasure row saves 229 trusted interior checks and 58,521 total checks, only with the extra indexing premise. The older results reproduce under the raw-span rule in the same program. None of this certifies the separate height bits, parity tape, indexing itself, or the infinite conjecture.

```js
console.log((()=> {
const N=1048576,M=16290089,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const E=new Int32Array(N+1),V=new Int32Array(N+1);
for(let i=0;i<N;i++){let a=(p[i+1]-p[i])/2;E[i+1]=E[i]+a-(a&1?1:2);V[i+1]=V[i]+(a&1?0:1);}
const split=[4009,7884,15395,30747,61514,125575,256613,518330,1048576],C=[36,43,43,57,66,74,77,77];
function solve(a,b,B,e,indexed){
 const span=b-a, R=new Int32Array(span+1), hit=new Uint8Array(span+1);
 let k=a;
 function ok(i,j){return indexed?E[j]-E[i]+1+(V[j]>V[i])<=B:p[j]-p[i]<=2*B}
 for(let i=a;i<=b;i++){if(k<i)k=i;while(k<b&&ok(i,k+1))k++;R[i-a]=k-a;}
 const next=new Int32Array(span+1);next[span]=span;let scarce=0;
 for(let i=span-1;i>=0;i--){const t=R[i];if(t<span&&t-i<=e){if(t===i)throw Error("infeasible");scarce++;next[i]=t;for(let j=i+1;j<=t;j++)hit[j]=1;}else next[i]=next[i+1];}
 const vertices=[0];for(let i=1;i<span;i++)if(hit[i])vertices.push(i);vertices.push(span);
 const m=vertices.length,h=new Int32Array(m).fill(2**30),o=new Int32Array(m).fill(2**30);
 h[0]=0;o[0]=0;const sel=new Int32Array(span+1);
 let arcs=0;
 for(let u=0;u<m-1;u++){
   if(h[u]===2**30)continue;
   const x=vertices[u],stamp=u+1,limit=next[x];
   let i=x,g=0,active=0,lastAdded=-1;
   for(let v=u+1;v<m&&vertices[v]<=limit;v++){
    const y=vertices[v], trust=h[u]+(y<span);
    if(trust>h[v])continue;
    arcs++;
    while(i<y&&R[i]<y){
     if(sel[i]===stamp)active--;
     let j=R[i];
     while(active<e+1){
      while(j>i&&sel[j]===stamp)j--;
      if(j<=i)throw Error("not enough");
      sel[j--]=stamp;g++;active++;
     }
     i++;
    }
    const q=o[u]+g;
    if(trust<h[v]||q<o[v]){h[v]=trust;o[v]=q;}
   }
 }
 const trust=h[m-1],optional=o[m-1];
 return {trust,optional,total:trust+optional+1,scarce,arcs};
}
const out=[];
for(const model of [false,true])for(const e of [1,2,3]){
 const rows=C.map((B,i)=>solve(split[i],split[i+1],B,e,model));
 out.push({model,e,trust:rows.reduce((a,b)=>a+b.trust,0),total:rows.reduce((a,b)=>a+b.total,0),rows});
}
return out;
})());
```
