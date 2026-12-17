# One erased repair form: four common forms at height two, five at height one

**PROVED for the two specified integral four-coordinate libraries.** Keep all eight base forms, and permit loss of any one of the added affine forms. At every prime and every residue extension use the same integral repair bank for both frames. The [clean common optimum](https://github.com/eliottcassidy2000/math/blob/cae88817e7bfe4bbdc2c2591b7d41605486db379/research/project11-affine-selectors-two-private-three-common-integral-repairs.md) is three. With one erasure the exact tradeoff is:

| Coefficient height bound | Minimum extra forms | Attaining bank |
|---:|---:|---|
| 1 | 5 | x₁−x₄; x₁+x₂+x₃; x₂−x₃+x₄; x₁−x₃−x₄; x₁+x₂+x₄ |
| 2 or larger | 4 | x₁+x₂+x₃; 1−x₂−2x₃−2x₄; x₁−x₂−2x₃−x₄; 2x₁−x₂+x₃+x₄ |

The height is the largest absolute coefficient including constant. This uses the two frames in [the height-strata note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7bd576b7566812c405d42027bad92cc61fdec061/research/polynomial-selector-four-coordinate-small-prime-and-height-strata.md). The [sharp single-frame sparsity calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b88f0af0580ab1bafe1f67301cccae6585b62308/research/polynomial-selector-height-three-sharp-all-prime-affine-repairs.md) prices a different resource: smaller support in two clean private forms. No assertion is made about losing an original form or about the global height estimate.

## Lower bound: a rigid set of clean triples

At least four forms are necessary because deleting one from a three-bank would give a common two-bank. For height one there are exactly **three** clean common triples, up to independently negating the forms and permuting them. There must be four distinct clean triples inside any erasure-tolerant four-bank. Repeated or proportional forms cannot evade that count: deleting a different form would leave a triple with at most two effective directions. A constant form is also useless. Thus height one needs five or more.

For the three-triple census, test only the original bad points at primes 2,3,5,7,11,13. After successive primes the counts are 2696, 24, 6, 6, 6, 3. The three remaining triples are then verified at every prime by the rank test below; the finite screen is an exact lower certificate, not an assumption about the remaining primes.

## Normal witnesses keep value and tangent on the same point

At a bad point with available tangent span H, let v range over projective nonzero annihilators of H. A repair form c+g·x contributes to v precisely when both c+g·x and g·v are nonzero at that **same point**. A bank repairs H iff it contributes to every such v; it survives one erased added form iff every v has at least two contributors. This is the observation-versus-physical-availability distinction in the [shared-edge fault atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/dual-face-shared-edge-faults.md): one form's deletion removes its contribution everywhere, not just one independent report.

For the upper bounds, delete each added form in turn, then use the [affine marked-minor check](https://github.com/eliottcassidy2000/math/blob/cae88817e7bfe4bbdc2c2591b7d41605486db379/research/project11-affine-selectors-two-private-three-common-integral-repairs.md) for all possible zero patterns. It checks the rank of the zero system, its augmentation by the constant column, and the gradient complement at the same prime. Rank and affine consistency do not change on finite extension. The replay exactly verifies every sub-bank.

```js
const arrays=[
 [[-2,-2,3,2],[2,3,-3,-1],[3,1,-1,-2],[-3,-1,2,3]],
 [[-8,-4,9,4],[-5,4,6,-4],[-3,-9,5,8],[-2,-6,4,5]]
];
const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const mod=(x,p)=>(x%p+p)%p;
function rank(R,p){
 const A=R.map(r=>r.map(x=>mod(x,p)));let k=0;
 for(let j=0;j<(A[0]?.length??0)&&k<A.length;j++){
  const i=A.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;
  [A[i],A[k]]=[A[k],A[i]];
  for(let i=k+1;i<A.length;i++)if(A[i][j]){
    const a=A[i][j],b=A[k][j];
    for(let l=j;l<A[0].length;l++)A[i][l]=mod(b*A[i][l]-a*A[k][l],p);
  } k++;
 } return k;
}
function bad(A,p){
 const B=[];
 for(let i=0;i<p**4;i++){
  const x=I.map((_,j)=>Math.floor(i/p**j)%p);
  const S=I.map((_,j)=>j).filter(j=>!x[j]);
  if(!S.length)continue;
  const H=A.filter(a=>mod(1+dot(a,x),p)).map(r=>S.map(j=>r[j]));
  const k=rank(H,p);
  if(k<S.length)B.push({p,x,S,H,k,d:S.length-k});
 } return B;
}
function repairs(B,C){
 const C1=C.map(([c,...g])=>B.map(z=>{
  if(!mod(c+dot(g,z.x),z.p))return null;
  const a=z.S.map(j=>g[j]);
  return rank([...z.H,a],z.p)>z.k?a:null;
 }));
 const one=C1.map(V=>V.reduce((m,a,i)=>a&&B[i].d===1?m|(1n<<BigInt(i)):m,0n));
 const F=B.reduce((m,z,i)=>z.d===1?m|(1n<<BigInt(i)):m,0n);
 const two=B.map((z,i)=>z.d===2?i:-1).filter(i=>i>=0),ways=[];
 if(B.some(z=>z.d>2))return {ways,two};
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if((one[i]|one[j])===F&&two.every(k=>C1[i][k]&&C1[j][k]&&rank([...B[k].H,C1[i][k],C1[j][k]],B[k].p)===B[k].S.length))ways.push([C[i],C[j]]);
 return {ways,two};
}
const C=Array.from({length:243},(_,i)=>Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3-1)).filter(a=>a.find(x=>x)!==-1&&a.slice(1).some(Boolean));

function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
function det(A){
 if(!A.length)return 1;if(A.length===1)return A[0][0];
 return A[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
}
const nums=n=>Array.from({length:n},(_,i)=>i);
function ix(m,n){return nums(n).filter(i=>m>>i&1)}
function certify(A,R){
 const forms=I.map(x=>[...x,0]).concat(A.map(x=>[...x,1]),R.map(([c,...g])=>[...g,c]));
 const n=forms.length,F=(1<<n)-1;
 const gs=Array.from({length:1<<n},()=>new Int32Array(6));
 const es=Array.from({length:1<<n},()=>new Int32Array(6));
 for(let t=1;t<=F;t++){const J=ix(t,n),d=J.length;
  if(d<=5)for(let m=1;m<32;m++){const S=ix(m,5);if(S.length!==d)continue;
   const z=det(J.map(j=>S.map(k=>forms[j][k])));const D=m&16?es:gs;
   D[t][d]=gcd(D[t][d],z);
  }
  for(let j=t;j;j&=j-1){const Q=t^(j&-j);for(let d=1;d<=5;d++){
   gs[t][d]=gcd(gs[t][d],gs[Q][d]);es[t][d]=gcd(es[t][d],es[Q][d]);}
  }
 }
 const primes=new Set();let bad=null;
 for(let t=0;t<=F;t++){
  const H=F^t, Z=ix(t,n).map(j=>forms[j]),Y=ix(H,n).map(j=>forms[j].slice(0,4));
  let N=gs[H][4];
  if(!N){let d=4;while(d&&!gs[t][d])d--;
    N=es[t][d+1];if(!N)return {ok:false,prime:"Q",t};
  }
  for(let p=2;p<=N;p++)if(N%p===0){
   while(N%p===0)N/=p;primes.add(p);
   if(rank(Y,p)<4&&rank(Z,p)===rank(Z.map(x=>x.slice(0,4)),p))return {ok:false,prime:p,t};
  }
 }
 return {ok:true,checkedPrimes:[...primes].sort((a,b)=>a-b)};
}

function normals(B){
 return B.flatMap(z=>Array.from({length:z.p**z.S.length},(_,i)=>z.S.map((_,j)=>Math.floor(i/z.p**j)%z.p))
 .filter(v=>v.find(x=>x)===1&&z.H.every(r=>mod(dot(r,v),z.p)===0)).map(v=>({...z,v})));
}
function masks(B,forms){
 return forms.map(([c,...g])=>B.reduce((m,z,i)=>mod(c+dot(g,z.x),z.p)&&mod(dot(z.S.map(j=>g[j]),z.v),z.p)?m|(1n<<BigInt(i)):m,0n));
}
function pairs(M,F){
 const T=[];
 for(let i=0;i<M.length;i++)for(let j=i;j<M.length;j++){const s=M[i]|M[j],t=M[i]&M[j];T.push({i,j,s,t,z:F^s});}return T;
}
function quad(M,F){
 const T=pairs(M,F);
 for(let i=0;i<T.length;i++)for(let j=i;j<T.length;j++){
  const A=T[i],B=T[j];if((A.z&~B.t)===0n&&(B.z&~A.t)===0n)return [A.i,A.j,B.i,B.j];
 }return null;
}

const R4=[[0,1,1,1,0],[1,0,-1,-2,-2],[0,1,-1,-2,-1],[0,2,-1,1,1]], R5=[[0,1,0,0,-1],[0,1,1,1,0],[0,0,1,-1,1],[0,1,0,-1,-1],[0,1,1,0,1]];
for(const R of [R4,R5])for(let i=0;i<R.length;i++)
  if(!arrays.every(A=>certify(A,R.filter((_,j)=>j!==i)).ok))throw Error("erasure witness");
const P=[2,3,5,7,11,13], B=normals(P.flatMap(p=>arrays.flatMap(A=>bad(A,p)))), M=masks(B,C);
const H=P.map(p=>(1n<<BigInt(B.filter(z=>z.p<=p).length))-1n);
const count=P.map(()=>0), good=[];
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)for(let k=j+1;k<C.length;k++){
 const v=M[i]|M[j]|M[k];
 for(let l=0;l<P.length;l++){
   if((v&H[l])!==H[l])break;
   count[l]++;if(l===P.length-1)good.push([C[i],C[j],C[k]]);
 }
}
if(count.join()!=="2696,24,6,6,6,3" ||
 !good.every(R=>arrays.every(A=>certify(A,R).ok)))throw Error("three-bank census");
```
