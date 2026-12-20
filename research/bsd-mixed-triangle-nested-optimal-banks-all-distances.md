# One ordering of mixed queries is optimal at every distance

For a fixed split of k roots and m leaves, 2≤k≤m, the optimal fixed banks in [the paired-extension theorem](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md) can be chosen **nested**:
```
B_1 ⊂ B_2 ⊂ ... ⊂ B_k,
|B_1|=binom(k+m−1,2),   |B_d|=d[binom(k,2)+binom(m,2)] for d≥2.
```
Thus a single order of physical triangle readings reaches every optimal noise budget at the corresponding prefix, without replacing earlier reads. This is stronger than finding a separately optimal set for each d. The scope is finite switching, not a verification of the BSD argument.

## A common extension rule for all distances

Use the same old-vertex order at every distance. On equal old shores of size h≥d let M_s pair root j with leaf j+s modulo h. Add one root r and one leaf l. Gauge old edges to zero when testing a difference trivial on the old switching class. The two rails X,Y are the new stars and a *joint* reading at an old vertex v is X_v+Y_v+z, for z the r–l bit.

At d=2 use the paired path: delete the root-0 to leaf-0 edge from M_0∪M_1, read the path from both new vertices and read both endpoints jointly. The XOR of the block is zero, and its kernel is only the new switches, so the distance is two.

At **every d≥3**, including even d, now use a common rule: read *all joint triangles* and read both rails on M_0∪…∪M_(d−2). Each new same-shore edge has one joint reading and d−1 others.

* For odd d the rail graph is a union of (d−1)/2 Hamilton cycles. If exactly one rail varies it contributes d−1 cuts and some joint reading is nonzero. If both vary, their cuts already suffice. If neither varies all joint readings agree: either all zero gives a pure switch, or 2h nonzero suffices.
* For even d≥4 the first d−2 matchings give (d−2)/2 Hamilton cycles and the last matching remains. Both varying rails give at least 2(d−2)≥d. With one varying rail, its cycle cuts give d−2. If two or more joint readings are nonzero this suffices. If exactly one is nonzero, the varying rail has a single exceptional vertex, because its other rail is constant. The last perfect matching necessarily crosses that exception and supplies the missing report. Neither rail varying is as before.

Consequently each pair extension is incidence-tight and nested from d=2 onward. The d=2 endpoint triangles are among the joint readings at d=3, and its path is contained in the first two matchings.

## From local nesting to the whole rectangle

At distance d begin with the complete mixed bank on the initial d roots and d leaves. Apply the paired extensions in order until the two shores have size k. Changing from d to d+1 absorbs the first paired extension into a larger complete seed, so no earlier triangle is lost. Each subsequent paired extension is nested as above.

Finally add excess leaves using the [single-shore cut construction](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md) with the first d matchings and, on any already-added excess leaf, the first d roots. Those choices are also nested in d. Since B_2 has full switching rank, any basis of its rows can serve as B_1. This gives the asserted physical reading order and an explicit parity check for what changes at every even stage.

The switching-code distance is a guarantee against arbitrary errors and marked erasures with 2e+f<d at that prefix. It does not assume that a particular intermediate calculation uses clean raw reports. The result is about the freely chosen bank, not the extra cost of keeping a prescribed crossed-anchor bank. It also says nothing about parallel depth; [parallel decoders on wide shores](https://github.com/eliottcassidy2000/math/blob/860e0119c0592dc066621eb355bcca08f2f0c459/research/euler-bsd-mixed-bank-odd-shore-ghost-factor-packing.md) are a separate optimization.

## Replay

```js
function bank(k,m,d){
 if(!(2<=d&&d<=k&&k<=m))throw Error("parameters");
 const R=Array.from({length:k},(_,i)=>i),L=Array.from({length:m},(_,i)=>k+i),T=[];
 const add=(a,b,c)=>T.push([a,b,c].sort((i,j)=>i-j));
 function pairs(A,f){for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)f(A[i],A[j]);}
 function match(h,s,f){for(let j=0;j<h;j++)f(j,(j+s)%h);}
 pairs(R.slice(0,d),(a,b)=>L.slice(0,d).forEach(c=>add(a,b,c)));
 pairs(L.slice(0,d),(a,b)=>R.slice(0,d).forEach(c=>add(a,b,c)));
 for(let h=d;h<k;h++){
   const r=R[h],l=L[h];
   const rails=(i,j)=>{add(r,R[i],L[j]);add(l,R[i],L[j]);};
   if(d===2){
     match(h,0,(i,j)=>{if(i!==0)rails(i,j);});
     match(h,1,rails);
     add(r,l,R[0]);add(r,l,L[0]);
   }else{
     for(let s=0;s<d-1;s++)match(h,s,rails);
     for(let i=0;i<h;i++){add(r,l,R[i]);add(r,l,L[i]);}
   }
 }
 for(let h=k;h<m;h++){
   const l=L[h];for(let s=0;s<d;s++)match(k,s,(i,j)=>add(l,R[i],L[j]));
   for(let j=k;j<h;j++)for(let i=0;i<d;i++)add(l,L[j],R[i]);
 }
 return T;
}
function verify(k,m,d,T,brute){
 const n=k+m,E=T.map(x=>x.join());
 if(E.length!==new Set(E).size||E.length!==d*(k*(k-1)+m*(m-1))/2)throw Error("size");
 const counts=new Map(),N=new Set();
 for(const x of T){
  const r=x.filter(v=>v<k),l=x.filter(v=>v>=k);
  if(!r.length||!l.length||new Set(x).size!==3)throw Error("mixed");
  const K=(r.length===2?r:l).join();counts.set(K,(counts.get(K)||0)+1);
 }
 if(counts.size!==T.length/d||[...counts.values()].some(n=>n!==d))throw Error("same-shore");
 if(!brute)return;
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)N.add(i+","+j);
 const M=new Map([...N].map((e,i)=>[e,1<<i])), Q=T.map(([a,b,c])=>(M.get(a+","+b)||0)^(M.get(a+","+c)||0)^(M.get(b+","+c)||0));
 let dist=Infinity;for(let u=1;u<1<<M.size;u++){
  let y=0;for(let q of Q){let z=u&q,b=0;for(;z;z&=z-1)b^=1;y+=b;}
  dist=Math.min(dist,y);
 }if(dist!==d)throw Error([k,m,d,dist]);
}
for(let m=2;m<=12;m++)for(let k=2;k<=m;k++)for(let d=2;d<=k;d++)verify(k,m,d,bank(k,m,d),k+m<=7);

for(let m=2;m<=12;m++)for(let k=2;k<=m;k++)for(let d=2;d<k;d++){
const bigger=new Set(bank(k,m,d+1).map(v=>v.join()));if(bank(k,m,d).some(v=>!bigger.has(v.join())))throw Error("nesting");
}

```
