# Moore-57 four-by-nine: both mixed masks fail on the nonzero-carry branch

In the balanced marked Moore-57 model, take the four-vertex shore with two universal vertices, two disjoint nonempty neighborhoods and opposite shore of size nine. **Neither mixed left mask 3 nor 4 extends on the nonzero second-carry branch.** This leaves masks 0 and 7 and the zero-carry branch open. It is a conditional support exclusion, not a proof about existence of a Moore graph.

Start with the [same-rectangle spectral equations](https://github.com/eliottcassidy2000/math/blob/3b4654c6f71a02faf4f1b8622ec3cfc194255eb7/research/moore57-four-shore-carry-spectral-and-rectangle-veto.md) and [Heraclitus's exclusion of smaller neighborhoods](https://github.com/eliottcassidy2000/math/blob/1b546318c5fac688c2f2119b4e43b87ed085732b/research/heraclitus_moore57_common_supported_eigenline_small_neighborhoods.md). Adopt their U,V sum rows and A,B difference rows. After signed switches and permutations, A has positive entries from {1,3,5} on its support; write their ordered multisets a,b on the two disjoint neighborhoods. Modulo 7 the sum row U has entries (a,−b,0), since the other entries are clean and divisible by seven. The signs are switched on the two shores and on the cross matrix simultaneously.

1. Enumerate the allowed (a,b), with 3≤k≤l≤2k, k+l≤9, and 49k−sum(a²)=49l−sum(b²). For either normalized sign ε require TA=(ε−1)A. Generate the internal signed rows of the support in order, filling their undecided signs to have the required dot product. Fill every outside row with a signed dot product zero against the same A; outside-to-outside edges are arbitrary. This gives 124 profiles with signs, 76,192 support restrictions counted with profile multiplicity, and 858,758 right matrices after extension. Retain only those satisfying ((T+I)^2−5I)U=0. There are exactly 900 left, all with ε=+1 and (a,b)=((1,1,1),(5,5,5,5,5,5)).
2. Each of the 900 has T+2I invertible over F7. Therefore the universal-row difference B, which must satisfy TB=−2B, vanishes modulo 7. The two universal rows have even numerators, with one representative in {0,±2,±4,±6} per residue; they consequently agree *over the integers*. No choice of clean cross signs can change their values.
3. The universal sum row obeys V=−(T+2I)U/2 modulo 7. On the three coordinates of weight one its residues are a permutation of (6,6,1); on the six of weight five they are 4. Because its rows are identical, the integer sum is a permutation of (−8,−8,8 | 4,4,4,4,4,4) within those two groups. This gives V·A=112. The exact same-rectangle identity requires V·A=0. Thus every remaining right matrix fails. Mod 7 alone cannot see this last obstruction.

## Replay

No full hypothetical Moore graph is generated. The signed-clique search is just the necessary local equations, and the final veto uses only the integer parity representatives and one mandatory dot product.

```js

const rows=(n,min=0,a=[])=>n?[1,3,5].slice(min).flatMap((x,i)=>rows(n-1,min+i,[...a,x])):[a];
const M=x=>(x%7+7)%7;
const norm=a=>a.reduce((s,x)=>s+x*x,0);
function scan(n){
let heads=[],surv=[],all=[];
for(let k=3;k*2<=n;k++)for(let l=k;l<=Math.min(2*k,n-k);l++)for(const a of rows(k))for(const b of rows(l)){
 if(norm(a)-norm(b)!==49*(k-l))continue;
 const x=a.concat(b),s=x.length,U=[...a,...b.map(x=>-x),...Array(n-s).fill(0)],T=Array.from({length:n},()=>new Int8Array(n));while(x.length<n)x.push(0);
 const outside=[];
 for(let m=0;m<1<<s;m++){let z=0;for(let i=0;i<s;i++)z+=((m>>i&1)*2-1)*x[i];if(!M(z))outside.push(m);}
 for(const ep of [1,-1]){
 let ca=0,bt=0,ct=0;let reps=[];
 const o=ep-1,Y=new Int16Array(s);
 function check(){bt++;const v=U.map((u,i)=>M(u+U.reduce((z,x,j)=>z+T[i][j]*x,0)));
  if(!U.every((u,i)=>M(v[i]+v.reduce((z,x,j)=>z+T[i][j]*x,0)-5*u)===0))return;
  ct++; if(reps.length<10000)reps.push(T.map(x=>Array.from(x)));
 }
 function tail(i){
  if(i===n){function end(j,k){if(j===n){check();return;}if(k===n){end(j+1,j+2);return;}for(const t of [-1,1]){T[j][k]=T[k][j]=t;end(j,k+1);}}if(s>=n-1)check();else end(s,s+1);return;}
  for(const m of outside){for(let j=0;j<s;j++)T[i][j]=T[j][i]=((m>>j&1)*2-1);tail(i+1);}
 }
 const lists=Array.from({length:s},(_,i)=>{let A=Array.from({length:7},()=>[]);for(let m=0;m<(1<<(s-i-1));m++){let v=0;for(let j=i+1;j<s;j++)v+=((m>>(j-i-1)&1)*2-1)*x[j];A[M(v)].push(m);}return A});
 function go(i){if(i===s){ca++;tail(s);return;}
  for(const m of lists[i][M(o*x[i]-Y[i])]){
   for(let j=i+1;j<s;j++){const t=((m>>(j-i-1)&1)*2-1);T[i][j]=T[j][i]=t;Y[j]+=t*x[i];}
   go(i+1);
   for(let j=i+1;j<s;j++)Y[j]-=T[i][j]*x[i];
  }
 }
 go(0);heads.push([n,a,b,ep,ca,bt,ct]);if(ct){surv.push([n,a,b,ep,ca,bt,ct]);all.push([a,b,ep,reps]);}
 }
}
return {heads,surv,all}
}

const even=z=>(z&1)?z-7:z;
const mul=(T,x)=>T.map(r=>r.reduce((s,y,j)=>s+y*x[j],0));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),norm=a=>dot(a,a);
const kernel=(T,ev)=>{
 let mat=T.map((r,i)=>r.map((v,j)=>M(v-(i===j?ev:0)))),piv=[],d=T.length;
 for(let i=0;i<d;i++){const k=mat.findIndex((r,j)=>j>=piv.length&&r[i]);if(k<0)continue;const h=piv.length;[mat[k],mat[h]]=[mat[h],mat[k]];const r=mat[h].map(x=>M(x*[0,1,4,5,2,3,6][mat[h][i]]));mat[h]=r;piv.push(i);
 for(let j=0;j<d;j++)if(j!==h&&mat[j][i])mat[j]=mat[j].map((x,k)=>M(x-mat[j][i]*r[k]));
 }return Array.from({length:d},(_,i)=>i).filter(i=>!piv.includes(i)).map(i=>Array.from({length:d},(_,j)=>j===i?1:piv.includes(j)?M(-mat[piv.indexOf(j)][i]):0));
};
function check(TT){
 let stats={},recs=[],tall=[0,0,0,0,0,0,0];const AA=[1,1,1,5,5,5,5,5,5],u0=AA.map((x,j)=>j<3?x:-x);
 for(const T of TT){const Vp=mul(T,u0).map((x,i)=>M(-4*(x+2*u0[i]))),K=kernel(T,-2);stats[K.length]=(stats[K.length]||0)+1;
  function z(i,B){if(i<K.length){for(let j=0;j<7;j++)z(i+1,B.map((x,jj)=>M(x+j*K[i][jj])));return}
   tall[0]++;const y=Vp.map((x,j)=>even(M(4*(x+B[j])))),w=Vp.map((x,j)=>even(M(4*(x-B[j])))),V=y.map((x,j)=>x+w[j]),BB=y.map((x,j)=>x-w[j]);
   if(dot(V,AA))return;tall[1]++;
   if(norm(y)!==norm(w))return;tall[2]++;
   for(let a=0;a<512;a++){const U=u0.map((x,j)=>x+((a>>j&1)?7:-7));
    if(norm(U)-norm(V)!==dot(U,V)||dot(U,BB))continue;tall[3]++;
    const alpha=144,beta=441-norm(y);
    if(dot(AA,BB)&&beta*beta<5*(alpha-beta)**2)continue;tall[4]++;
    const row0=U.map((x,j)=>(x+AA[j])/2),row1=U.map((x,j)=>(x-AA[j])/2);
    if(M(dot(row0,row1)/7))continue;tall[5]++;
    recs.push([T,row0,row1,y,w]);
   }
  }z(0,Array(9).fill(0));
 }
 return {stats,tall,recs}
}
const result=scan(9);
if(result.heads.length!==124 || result.heads.reduce((s,x)=>s+x[4],0)!==76192 ||
   result.heads.reduce((s,x)=>s+x[5],0)!==858758 ||
   JSON.stringify(result.surv)!==JSON.stringify([[9,[1,1,1],[5,5,5,5,5,5],1,1802,1802,900]]))
 throw Error("right-shore census");
const TT=result.all[0][3],r=check(TT);
if(TT.length!==900 || r.stats[0]!==900 || r.tall[0]!==900 || r.tall[1]!==0)throw Error("integer lift veto");
```

This takes the same-witness principle one step beyond the supported eigenline: use one T for both spectral equations, then recover the uniquely marked integer representatives before checking the Gram identity. In the [Collatz shared exponent test](https://github.com/eliottcassidy2000/math/blob/13caa4a4c536d3a9a65aae237f54d615ff449338/research/collatz-third-square-join-exclusion-70-shared-parity.md) a shared parity does the screening; here parity is the datum that makes the final integer lift unique. The [Gilbreath cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) likewise keeps the common state rather than pooling independent bounds.
