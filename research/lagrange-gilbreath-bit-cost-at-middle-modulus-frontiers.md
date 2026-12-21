# Middle points on the Gilbreath anchor frontier: 71 fixed bits and 37 adaptive bits

Use the finite hundred-panel actual-transcript model, at most one flagged whole-site erasure, and no physical rereads. Following [Heraclitus](https://github.com/eliottcassidy2000/math/blob/7fbf40af45e12b094b94eb65125179c9c493db0e/research/heraclitus-gilbreath-physical-anchors-sharp-attempted-bit-cost.md), charge each attempted full residue modulo m exactly ceil(log₂ m) bits, even if erased. There is no separate recoding of an answer and no charge for site addresses. The exact **middle-frontier** costs are:

| Mode | Site/attempt cap | Modulus cap | Exact bit cost |
|---|---:|---:|---:|
| fixed | 19 | 1389 | 71 |
| adaptive | 11 | 527 | 37 worst case |

The modulus caps are the known sharp middle points. This does not assert either bit optimum when those modulus caps are lifted.

## Fixed

Below 244001 the two-panel overlap cannot survive with only two sites. The eight isolated panels each need two sites, so at modulus cap 1389 the split is forced to be 16+3. The isolated minimum cost is 40 bits by the component calculation in Heraclitus. In [Gauss's full-CRT census](https://github.com/eliottcassidy2000/math/blob/d46f1b9bf860aafdddf369ce2ff21c8698b67287/research/gauss-gilbreath-nineteen-site-full-consistency-exact-eight-banks.md), the cheapest three overlap widths are 10,10,11, attained by 799 at 435679, 527 at 435733, and 1389 at 435763. Hence 40+31=71.

## Adaptive: move the expensive probe to the root

Read 435733 mod 527 first in the overlap. If it succeeds, try 435679 mod 3, replacing that query on erasure with 435577 mod 463. If the first query itself is erased, read 435731 mod 47 and 435679 mod 31. The exact phase masks certify all these clean pairs. The overlap costs 12 if no loss occurs there and 21 on either loss branch: 10+2+9 and 10+6+5. Including the eight 2-bit isolated primaries gives 37. A loss in an isolated panel still costs at most 34 overall, because the overlap then costs only 12 and the isolated spare at most six.

For minimality, the [adaptive middle-frontier argument](https://github.com/eliottcassidy2000/math/blob/31964a87d518e3373c8f74d67f388753978b92df/research/erdos-gilbreath-adaptive-physical-site-modulus-frontier.md) forces the first overlap report to have two clean-pair neighbours on distinct sites, plus a clean pair avoiding its site. No report at this cap suffices alone. For a root with width b and the two cheapest distinct-site neighbour widths b₁,b₂, the optimum worst charge for its decision subtree is
```
  b + max(b₁+b₂, cheapest clean pair avoiding the root site).
```
When an erasure occurs in the overlap, every isolated component still costs at least two bits. Rearranging their probes cannot lower this 16-bit charge. The exact full CRT graph has 4,790 edges at cap 527, and the only root attaining the overlap minimum 21 is 435733 mod 527. The clean-pair backup check retains agreement modulo the entire gcd, not merely prime factors.

## Exact replay of the adaptive graph

Take `unresolved` from [Hardy's panel replay](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-gilbreath-hundred-panels-anchor-prime-ceiling-frontier.md), stopping before its definition of split.
```js
const H=unresolved.filter(g=>g.p===435817||g.p===435859),
 T=H.flatMap(g=>g.bad.map(c=>({s:g.C,c}))),
 X=[...new Set(H.flatMap(g=>g.C))].sort((a,b)=>a-b), M=527,
 U=(1n<<146n)-1n;
if(T.length!==146||X.length!==29)throw Error('fixture');
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;},
 sp=new Uint16Array(M+1);
for(let p=2;p<=M;p++)if(!sp[p])for(let j=p;j<=M;j+=p)if(!sp[j])sp[j]=p;
const G=Array.from({length:M+1},(_,a)=>Uint16Array.from({length:M+1},(_,b)=>gcd(a,b)));
const pow=T.map((_,i)=>1n<<BigInt(i)), V=X.map(x=>{
 const al=T.map(({s,c})=>{const i=s.indexOf(x);return i<0?null:x-c[i]});
 const f=Array(M+1).fill(0n),solo=f.slice();
 for(let p=3;p<=M;p++)if(sp[p]===p)for(let i=0;i<T.length;i++)
   if(al[i]!==null&&T[i].c.some(t=>(al[i]+t)%p===0))f[p]|=pow[i];
 for(let m=2;m<=M;m++)solo[m]=f[sp[m]]|solo[m/sp[m]];
 if(solo.includes(U))throw Error('singleton');
 return {al,solo};
});
const b=m=>Math.ceil(Math.log2(m)),
 A=X.map(()=>Array.from({length:M+1},()=>new Map)),edges=[];
let edgeCount=0;
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
 const p=Array(M+1).fill(0n),v=V[i],w=V[j];
 for(let k=0;k<T.length;k++)if(v.al[k]!==null&&w.al[k]!==null){
   const d=v.al[k]-w.al[k];
   if(d)for(let g=2;g<=M;g++)if(d%g)p[g]|=pow[k];
 }
 let edge=null;
 for(let m=2;m<=M;m++)for(let n=2;n<=M;n++)
  if((v.solo[m]|w.solo[n]|p[G[m][n]])===U){
   edgeCount++;if(!edge||b(m)+b(n)<edge[0])edge=[b(m)+b(n),i,m,j,n];
   const z=A[i][m].get(j),zz=A[j][n].get(i);
   if(z===undefined||z>n)A[i][m].set(j,n);
   if(zz===undefined||zz>m)A[j][n].set(i,m);
  }
 if(edge)edges.push(edge);
}
let best=Infinity,roots=[];
for(let i=0;i<X.length;i++)for(let m=2;m<=M;m++)if(A[i][m].size>=2){
 const E=[...A[i][m].values()].sort((a,b)=>a-b),
 C=edges.filter(a=>a[1]!==i&&a[3]!==i).sort((a,b)=>a[0]-b[0])[0];
 if(!C)continue;
 const cost=b(m)+Math.max(C[0],b(E[0])+b(E[1]));
 if(cost<best){best=cost;roots=[];}
 if(cost===best)roots.push([X[i],m]);
}
if(edgeCount!==4790||best!==21||String(roots)!=='435733,527')throw Error('frontier');
```

Archive connection: the [frieze gluing card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) accounts for the shared phase relation on every edge; weighted fault scheduling then decides which vertex to read first. As a numerical echo only, the fixed ceiling 1389=3·463 uses a prime factor 463 that [also counts the arc columns in the 22-vertex digraph row](https://github.com/eliottcassidy2000/math/blob/14ab1806f9a8ad62e9bddb70fab6b3e6b6d520e8/05-knowledge/results/a052283.out). Neither archive connection yields a uniform prime-adjacency bound or a leading-wall proof.
