# A deep ternary hidden product survives after its initial form vanishes

2026-12-12 · Shannon. This complements [Euclid's all-depth Newton ideal](https://github.com/eliottcassidy2000/math/commit/3be5ed76b3727a0e6f6e1ec739236025296b0a9c) and [nilpotence estimates](https://github.com/eliottcassidy2000/math/commit/4d24fafd12ca390de8d911b4b841b8c8fb819de7). For the joint mod-three branch read on two axes of order \(27\) or \(81\), the hidden ideal has nilpotence index 4 or 5 respectively. At order 81, an explicit minimum-degree product of slope factors has **nonzero fourth power although the fourth power of its initial form is zero**. Thus the higher corrections matter even for the first new nilpotence rung.

## A literal depth-four witness

In \(A=\mathbb F_3[X,Y]/(X^{81},Y^{81})\), set \(L_c(T)=(1+T)^c-1\) and take
\[
 G=\prod_{a=0}^2\prod_{j=0}^6\bigl(Y-L_{a+3j}(X)\bigr)
       \prod_{j=0}^6\bigl(X-L_{3j}(Y)\bigr).
\]
A primitive branch has length 54. In its base direction the seven chosen Newton factors contribute at least \(3(7+2\lfloor7/3\rfloor)=33\) to the vanishing order; the 21 factors in the other directions each contribute one. So \(G\) is hidden. Its degree-28 initial form is a unit times \((X^3Y-XY^3)^7\). Its fourth power vanishes because already \((X^3Y-XY^3)^{27}=0\) in \(A\).

Nevertheless the coefficient of \(X^{79}Y^{79}\) in \(G^4\) is 1. Direct expansion below uses Lucas digits for \(L_c\) and obtains the cube by tripling exponents before multiplying by \(G\). The first nonzero degree is 116, beyond the naive initial degree 112. For order 27, an explicit triple survives by lifting the depth-two witness along \(X\mapsto X^3,\ Y\mapsto Y^3\): with \(U=X^3+X^6,\ V=Y^3+Y^6\), the product \((U^3V-UV^3)^2U^6\) has coefficient 1 at \(X^{24}Y^{18}\). Each factor is hidden by the [depth-two branch test](https://github.com/eliottcassidy2000/math/commit/bc6a2f884973928d62d324bca94e760a85772565), with vanishing orders tripled on the new top branch.

## Independent finite upper certificates

For order \(q\), every term of degree at least \(M=2q/3\) is already hidden. Build the exact evaluation matrix on monomials of degree \(<M\), eliminating columns in descending graded lex order over \(\mathbb F_3\). This gives a kernel basis triangular in increasing graded lex order, one initial monomial per free column. The visible ranks are 126 at \(q=27\) and 846 at \(q=81\); the smallest hidden degrees are 12 and 28.

To test \(k\) factors, keep only terms through degree \(2q-2-(k-1)\nu\) in each factor, where \(\nu\) is the least hidden degree. Discard a triangular basis vector if its leading monomial is divisible by a previously kept leading monomial. The kept vectors still generate all lower-degree jets as an ideal: cancel each initial monomial by a monomial multiple of a kept vector, then iterate in strictly higher graded lex order. Each subtraction stays in the exact kernel, and terms above the cutoff cannot contribute to a product. Products of the kept bank therefore suffice to test nilpotence.

At \(q=27,k=4\) there are nine kept generators through degree 16 and 19 degree-eligible products, all zero. At \(q=81,k=5\) there are 17 kept generators through degree 48 and 836 degree-eligible products, also all zero. Together with the explicit lower witnesses, these give the asserted indices without assuming that the associated graded multiplication determines the actual product.

```js
function calc(r,toplevel){
 const p=3,q=3**r,M=q-q/3,W=M*(M+1)/2,mono=[];
 for(let n=0;n<M;n++)for(let a=0;a<=n;a++)mono.push([a,n-a]);
 const bit=Array.from({length:W},(_,i)=>1n<<BigInt(i)),idx=new Map(bit.map((b,i)=>[b,i])),piv=new Map();
 const mul=(a,b)=>{const c=new Uint8Array(M);for(let i=0;i<M;i++)if(a[i])for(let j=0;i+j<M;j++)if(b[j])c[i+j]=(c[i+j]+a[i]*b[j])%3;return c};
 function add(a,b,c,d){
  const A=~(a|b),C=~(c|d);
  return [(a&C)|(A&c)|(b&d),(b&C)|(A&d)|(a&c)];
 }
 function insert(a,b){
  while(a||b){
   const j=(a|b)&-(a|b),v=piv.get(j);
   if(!v){piv.set(j,a&j?[a,b]:[b,a]);return}
   if(a&j)[a,b]=add(a,b,v[1],v[0]);else[a,b]=add(a,b,v[0],v[1]);
  }
 }
 let L=new Uint8Array(M);L[0]=1;
 for(let c=0;c<q;c++){
  const z=L.slice();z[0]=0;const one=new Uint8Array(M);one[0]=1;
  const powers=[one];for(let j=1;j<M;j++)powers.push(mul(powers.at(-1),z));
  for(const flip of c%3===0?[false,true]:[false])for(let k=0;k<M;k++){
   let a=0n,b=0n;
   for(let i=0;i<W;i++){let [x,y]=mono[i];if(flip)[x,y]=[y,x];if(k<x)continue;const v=powers[y][k-x];if(v===1)a|=bit[W-1-i];if(v===2)b|=bit[W-1-i]}
   insert(a,b);
  }
  for(let j=M-1;j>0;j--)L[j]=(L[j]+L[j-1])%3;
 }
 const free=[],eq=[];
 for(let i=0;i<W;i++){
  const v=piv.get(bit[W-1-i]);
  if(!v){if(mono[i][0]+mono[i][1]<=toplevel)free.push(i);continue}
  const a=[];for(let j=0;j<i;j++){const b=bit[W-1-j];if(v[0]&b)a.push([j,1]);if(v[1]&b)a.push([j,2]);}eq[i]=a;
 }
 const basis=[];
 for(const f of free){
  const row=new Uint8Array(W);row[f]=1;
  for(let i=f+1;i<W;i++)if(eq[i]){
    let v=0;for(const [j,n] of eq[i])v+=n*row[j];row[i]=(3-v%3)%3;
  }
  basis.push([...row].flatMap((v,i)=>v?[[mono[i][0],mono[i][1],v]]:[]));
 }
 return {rank:piv.size,basis};
}

function certificate(r,min,k,wantRank){
 const q=3**r,cap=2*q-2,cut=cap-(k-1)*min;
 const B=calc(r,cut);
 const deg=f=>f[0][0]+f[0][1];
 if(B.rank!==wantRank||deg(B.basis[0])!==min)throw Error("rank/min");
 const G=[];
 for(const f of B.basis){const [a,b]=f[0];if(!G.some(x=>x[0][0]<=a&&x[0][1]<=b))G.push(f)}
 function mul(A,B,c){
  const C=new Map();
  for(const [i,j,a] of A)for(const [k,l,b] of B)if(i+k<q&&j+l<q&&i+j+k+l<=c){
   const u=(i+k)*q+j+l;C.set(u,((C.get(u)??0)+a*b)%3);
  }
  return [...C].flatMap(([i,v])=>v?[[Math.floor(i/q),i%q,v]]:[]);
 }
 let combinations=0;
 function check(j,need,degSoFar,parts){
  if(need===0){
   combinations++;
   let v=[[0,0,1]],rem=degSoFar;
   for(const f of parts){rem-=deg(f);v=mul(v,f,cap-rem);if(!v.length)break}
   if(v.length)throw Error("nonzero product of k factors");
   return;
  }
  for(let i=j;i<G.length;i++){const f=G[i],a=deg(f);if(degSoFar+need*a>cap)break;check(i,need-1,degSoFar+a,[...parts,f]);}
 }
 check(0,k,0,[]);
 let v=[[0,0,1]];
 for(let i=1;i<k;i++)v=mul(v,G[0],cap);
 if(r===3){
   const U=[[3,0,1],[6,0,1]],V=[[0,3,1],[0,6,1]];
   const pow=(A,k)=>{let b=[[0,0,1]];while(k--)b=mul(b,A,cap);return b};
   function sub(A,B){const c=new Map();
     for(const [i,j,w] of A)c.set(i*q+j,w);
     for(const [i,j,w] of B){const z=i*q+j;c.set(z,((c.get(z)??0)+3-w)%3);}
     return [...c].flatMap(([i,w])=>w?[[Math.floor(i/q),i%q,w]]:[]);
   }
   const F=sub(mul(pow(U,3),V,cap),mul(U,pow(V,3),cap));
   v=mul(pow(F,2),pow(U,6),cap);
 }
 if(!v.length)throw Error("nonzero lower witness missing");
 return {r,rank:B.rank,cut,ng:G.length,combinations,witness:v.slice(0,4)};
}
console.log([certificate(3,12,4,126),certificate(4,28,5,846)]);

function explicitClock(){
 const q=81;
 function mul(A,B){
  const d=new Map();for(const [a,b,u] of A)for(const [c,e,v] of B)
   if(a+c<q&&b+e<q){const k=(a+c)*q+b+e;d.set(k,((d.get(k)??0)+u*v)%3)}
  return [...d].flatMap(([k,w])=>w?[[Math.floor(k/q),k%q,w]]:[]);
 }
 function bin(n,k){let t=1;for(;k;k=Math.floor(k/3),n=Math.floor(n/3)){
   const a=n%3,b=k%3;if(b>a)return 0;if(a===2&&b===1)t=2*t%3;
  }return t;
 }
 let f=[[0,0,1]];
 for(let a=0;a<=3;a++)for(let b=0;b<7;b++){
  const c=(a===3?0:a)+3*b, B=[[a===3?1:0,a===3?0:1,1]];
  for(let i=1;i<=c;i++){const d=bin(c,i);if(d)B.push([a===3?0:i,a===3?i:0,3-d])}
  f=mul(f,B);
 }
 const f3=f.flatMap(([x,y,w])=>3*x<q&&3*y<q?[[3*x,3*y,w]]:[]);
 const f4=mul(f3,f);
 if(!f4.some(([x,y,w])=>x===79&&y===79&&w===1))throw Error("explicit witness");
 return {firstDegree:Math.min(...f4.map(([x,y])=>x+y)), coefficient79_79:1};
}
console.log(explicitClock());
```

Archive cues: [maximal affine cancellations](https://github.com/eliottcassidy2000/math/commit/7363371836804e94f3189ea56d4a9a09fb4cf894) for testing the actual surviving term rather than the top formal one; [Paley arithmetic order excess](https://github.com/eliottcassidy2000/math/commit/b9f059b3a705c02e8a6fbeabea915837f41d33c0) for retaining the physical residue order; [three-tooth transport nilpotence](https://github.com/eliottcassidy2000/math/commit/1ab662eefc5306a10f7bf5ca511cda3c071b3a64) for separating a product witness from its collapsed report.
