'use strict';
const A=require('node:assert/strict');
const mod=(n,q)=>(n%q+q)%q, T=n=>n%2?(3*n+1)/2:n/2;
const mat=(a,b,f)=>Array.from({length:a},(_,i)=>Array.from({length:b},(_,j)=>f(i,j)));
function host(sizes,forward){
 let L=[],which=[],j=0;
 for(let i=0;i<sizes.length;i++){let sl=[];for(let k=0;k<sizes[i];k++){sl.push(j++);which.push([i,k]);}L.push(sl);}
 let E=mat(j,j,(u,v)=>{if(u>=v)return false;
 let [i,x]=which[u],[k,y]=which[v];return k!==i+1||forward(i,x,y);});
 for(let u=0;u<j;u++)for(let v=u+1;v<j;v++)E[v][u]=!E[u][v];return {E,L};
}
function routes(g){const {E,L}=g;
return L[0].map(u=>{let x=L[0].map(v=>BigInt(u===v));
for(let k=1;k<L.length;k++)x=L[k].map(v=>L[k-1].reduce((s,z,j)=>E[z][v]?s+x[j]:s,0n));return x;});}
const C=host([12,12],(_,r,s)=>mod(T(r)-s,6)===0), W=routes(C);
let checks=0;
for(let k=0;k<=8;k++){
 const sets=Array.from({length:12},()=>new Set());
 for(let n=0;n<3*2**(k+2);n++){let rs=[n%12],v=n;
  for(let i=0;i<k;i++){v=T(v);let s=mod(v,12);A(W[rs.at(-1)][s]);rs.push(s);}
  let S=sets[rs[0]],key=rs.join();A(!S.has(key));S.add(key);checks++;
 }for(let s of sets)A.equal(s.size,2**k);
 let v=12*2**k-1;for(let j=0;j<=k;j++){A.equal(mod(v,12),11);v=T(v);}
}
console.log('Collatz: '+checks+' initial residues, exact bijection at depths 0..8.');
function compile(ms){
 let sizes=[2*ms[0].length], F=[];
 for(let z of ms){
  let paths=[];
  for(let i=0;i<z.length;i++)for(let j=0;j<z[0].length;j++)for(let b=0;b<Math.abs(Number(z[i][j]));b++)for(let k=0;k<2;k++)
    paths.push([2*i+k,2*j+(z[i][j]<0?1-k:k)]);
  sizes.push(paths.length,2*z[0].length);
  F.push((i,j)=>paths[j][0]===i,(i,j)=>paths[i][1]===j);
 }
 let W=routes(host(sizes,(k,i,j)=>F[k](i,j)));
 return W.filter((_,i)=>!(i&1)).map(r=>r.filter((_,i)=>!(i&1)).map((v,i)=>v-r[2*i+1]));
}
function prod(a,b){return mat(a.length,b[0].length,(i,j)=>a[i].reduce((s,x,k)=>s+x*b[k][j],0n));}
function transpose(a){return mat(a[0].length,a.length,(i,j)=>a[j][i]);}
let X=[[1n,0n,-2n],[0n,1n,1n]],Y=[[2n,1n],[-1n,1n],[0n,2n]],Z=[[2n,1n],[1n,2n]];
A.deepEqual(compile([X,Y,Z]),prod(prod(X,Y),Z));
A.deepEqual(compile([transpose(X),X]),prod(transpose(X),X));
function pd(a){if(a.length===1)return a[0][0];return a[0].reduce((s,v,j)=>s+(j%2?-v:v)*pd(a.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n);}
function detRoutes(a){
 let n=a.length, S=[0], ops=[];
 for(let i=0;i<n;i++){let D=[];for(let m=0;m<1<<n;m++){let k=0;for(let w=m;w;w&=w-1)k++;if(k===i+1)D.push(m);}
 ops.push(mat(S.length,D.length,(l,r)=>{let x=S[l],y=D[r];if((x&y)!==x)return 0n;
 let j=31-Math.clz32(x^y),c=0;
 for(let k=j+1;k<n;k++)if(x>>k&1)c++;
 return c%2?-a[i][j]:a[i][j];
 }));S=D;}return compile(ops)[0][0];
}
for(const a of [Z,prod(transpose(X),X),[[1n,2n,3n],[4n,1n,-1n],[0n,2n,1n]]])
 A.equal(detRoutes(a),pd(a));
const SC=(p,m)=>mat(6,6,(i,j)=>1n+m*(BigInt(i===j)+BigInt(j===p[i])));
for(let m of [1n,2n,12n,210n]){
 let a=SC([1,2,3,4,5,0],m),b=SC([1,2,0,4,5,3],m);
 A.equal(pd(a),0n);A.equal(pd(b),(6n+2n*m)*2n*m**5n);
 for(const S of [a,b,transpose(a),transpose(b)])
  for(const r of S)A.deepEqual(r.toSorted((x,y)=>Number(x-y)),[1n,1n,1n,1n,1n+m,1n+m]);
}
A.equal(pd(SC([1,2,3,4,5,0],1n).slice(0,5).map(a=>a.slice(0,5)))===0n,false);
console.log('Signed composition, three determinant networks, and all six-site rank certificates checked.');
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const cutoff=48;
function pairs(X,R){let {E,L}=host([1,X,X,1,1],(i,v,w)=>i===0?prime(w+1):i===1?R(v+1,w+1):i===2?prime(v+1):true);
 E[L[4][0]][L[0][0]]=true;E[L[0][0]][L[4][0]]=false;let s=0;
 for(let v of L[1])for(let w of L[2])if(E[L[0][0]][v]&&E[v][w]&&E[w][L[3][0]]&&E[L[3][0]][L[4][0]]&&E[L[4][0]][L[0][0]])s++;return s;
}
for(let n=4;n<=cutoff;n+=2)A.equal(pairs(cutoff,(i,j)=>i+j===n),Array.from({length:n-1},(_,i)=>i+1).filter(i=>prime(i)&&prime(n-i)).length);
for(let d=2;d<=10;d+=2)A.equal(pairs(cutoff,(i,j)=>i+d===j),Array.from({length:cutoff-d},(_,i)=>i+1).filter(i=>prime(i)&&prime(i+d)).length);
console.log('Exact rooted prime-mask counts: all 23 even targets <=48 and five even gaps.');
