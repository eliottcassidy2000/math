'use strict';
const R=n=>Array.from({length:n},(_,i)=>i),eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
function board(a,b,c){let M=R(6).map(()=>R(6).map(()=>0));const put=(i,j,v=1)=>{M[i][j]=v;M[j][i]=1-v;};
 for(const i of R(3)){put(i,3+i);put(3+i,(i+1)%3);put(i,3+(i+1)%3,c>>i&1);}
 for(const [k,[i,j]] of [[0,1],[0,2],[1,2]].entries()){put(i,j,a>>k&1);put(i+3,j+3,b>>k&1);}return M;
}
function h(M){const n=M.length,S=1<<n,D=new Int32Array(S*n);for(const j of R(n))D[(1<<j)*n+j]=1;
 for(let s=1;s<S;s++)for(const j of R(n))if(D[s*n+j])for(const k of R(n))if(!(s>>k&1)&&M[j][k])D[(s|1<<k)*n+k]+=D[s*n+j];
 return R(n).reduce((a,i)=>a+D[(S-1)*n+i],0);}
function cycles(M){let c5=0,C=[];for(let i=0;i<M.length;i++){const f=(j,S,k)=>{
 if(M[j][i]){if(k===3)C.push(S);if(k===5)c5++;}
 if(k<5)for(let v=i+1;v<M.length;v++)if(!(S>>v&1)&&M[j][v])f(v,S|1<<v,k+1);};
 f(i,1<<i,1);}
 let d=0;for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)if(!(C[i]&C[j]))d++;return [C.length,c5,d];}
const expect=[
 [[6,[29,31,33,37]],[7,[37]],[8,[45]]],
 [[4,[15,17]],[5,[19,23,27]],[6,[23,25,29,31,33,37]],[7,[33,37]],[8,[41,43,45]]]
];
for(let c=0;c<2;c++){let T=new Map;for(const a of R(8))for(const b of R(8)){
  const M=board(a,b,c), [x,y,z]=cycles(M), H=h(M);eq(H,1+2*(x+y)+4*z);
  const r=20-M.reduce((s,u)=>{let n=u.reduce((p,q)=>p+q);return s+n*(n-1)/2;},0);eq(x,r);
  if(!T.has(x))T.set(x,new Set);T.get(x).add(H);
 }
 eq([...T].sort((a,b)=>a[0]-b[0]).map(([x,S])=>[x,[...S].sort((a,b)=>a-b)]),expect[c]);}
const A=board(1,1,1),B=board(1,3,1),C=board(5,1,1);
eq([cycles(A),cycles(B),cycles(C)],[[5,4,0],[5,4,1],[6,5,0]]);
eq([h(A),h(B),h(C)],[19,23,23]);
const ext=(M,k)=>[...M.map((r,i)=>r.concat([1-(k>>i&1)])),[...R(6).map(i=>k>>i&1),0]];
let E=[];for(const k of R(64)){const a=h(ext(B,k)),b=h(ext(C,k));if(Math.abs(a-b)===2)E.push([k,a,b]);}
eq(E,[[17,77,75],[44,131,133]]);
const aff=w=>{let a=1,b=0,d=1;for(const x of w){if(x==='1'){a*=3;b=3*b+d;}d*=2;}return [a,b,d];};
const parity=(n,k)=>{let s='';for(let j=0;j<k;j++){let b=n%2;s+=b;n=b?(3*n+1)/2:n/2;}return s;};
const W=['00001011010','11011011000','00000000101'];
eq(W.map(aff),[[81,1904,2048],[729,1085,2048],[9,1792,2048]]);
eq(W.map((_,i)=>parity([912,507,256][i],11)),W);
eq((729-2048)*1792+(2048-9)*1085,-151333);eq(-151333%7,-0);if(-151333%49===0)throw Error('missing second-digit defect');
const mod=(a,m)=>(a%m+m)%m;
for(const [i,[a,b,d]] of W.map(aff).entries())for(let x=0;x<7;x++)eq(mod((a*x+b)*2,7),mod([1,2,4][i]*x,7));
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1;}
eq([81041,23843719,21911431].map(prime),[true,true,true]);
const pp=(m,a)=>23**m+272**a*296**(m-a);eq([pp(2,1),pp(3,1),pp(3,2)],[81041,23843719,21911431]);
const diag=[1,1,3].flatMap(i=>[1,1,1,1,1,1,7].map(j=>i*j));eq([diag.filter(x=>x%3===0).length,diag.filter(x=>x%7===0).length],[7,3]);
console.log('Latin frame 21-gap, apex pairs, marked Collatz lifts, and integral mode gluing verified.');
