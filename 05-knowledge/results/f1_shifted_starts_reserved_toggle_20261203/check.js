
const th=x=>x*(x*x-1n)/6n;
function H0(B){
 const G=4n*(B-1n)+1n;
 let n=0n,i=0n;
 for(const [s,r,t,count] of [[1n,1n,1n,B-1n],[B,1n,1n,B-1n],[B,B,1n,B-1n],[B,B,B,B-1n],[1n,1n,1n,1n]])for(let j=0n;j<count;j++,i++){
  const x=4n+4n*(G-1n-i);
  for(const a of [0n,r+t,r+s,t+s])n+=th(x+a);
 }
 return n;
}
function co(fn,x){
 let a=Array.from({length:5},(_,i)=>fn(x+BigInt(i)));const c=[];
 while(a.length){c.push(a[0]);a=a.slice(1).map((v,i)=>v-a[i]);}return c;
}
const C=co(H0,1n);
const H=B=>{let z=1n,s=0n;for(let i=0;i<5;i++){s+=z*C[i];z=z*(B-1n-BigInt(i))/BigInt(i+1);}return s;};
const F=B=>B**4n+H(B)-H(B+1n);
const assert=require("node:assert/strict");
function make(B){
 const G=4*(B-1)+1,M=4*G,C=2*B+3,n=M+B+C;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));
 const put=(i,j)=>{A[i][j]=1;A[j][i]=0;};
 const moves=[];
 for(let i=0;i<G;i++){
  const [s,r,t]=i===G-1?[1,1,1]:[[1,1,1],[B,1,1],[B,B,1],[B,B,B]][Math.floor(i/(B-1))];
  const F=[];
  for(let k=0;k<4;k++){
   const v=4*i+k;
   for(let j=0;j<B;j++){
    if(j<s&&k>=2)put(v,M+j);else put(M+j,v);
    if(j<s)F.push([v,M+j]);
   }
   const w=[0,1+r+t,2+r,3+t][k];
   for(let j=0;j<C;j++)if(j<w)put(v,M+B+j);else put(M+B+j,v);
  }
  moves.push(F);
 }
 function state(q,unit){
   const D=A.map(r=>r.slice());
   const apply=F=>{for(const [x,y] of F){D[x][y]^=1;D[y][x]^=1;}};
   for(let j=0;j<4;j++)for(let k=0;k<Math.floor(q/(B**j))%B;k++)apply(moves[j*(B-1)+k]);
   if(unit)apply(moves.at(-1));
   return D;
 }
 return {state,M,n};
}
const degrees=A=>A.map(r=>r.reduce((s,z)=>s+z,0));
const score=(D,M)=>degrees(D).slice(0,M).reduce((s,d)=>s+th(BigInt(d+1)),0n);
const tri2=D=>degrees(D).reduce((s,d)=>s+d*(d-1)/2,0);
const count=(A,B)=>A.reduce((total,row,i)=>total+row.filter((v,j)=>i<j&&v!==B[i][j]).length,0);
for(let B=2;B<=6;B++){
 const {state,M,n}=make(B); assert.equal(n,19*B-9);
 const base=state(0,0), R=score(base,M), t=tri2(base);
 assert.equal(R,H(BigInt(B)));
 for(let q=0;q<B**4;q++){
  const A=state(q,0), D=state(q,1);
  assert.equal(score(A,M),R+BigInt(q));assert.equal(score(D,M),R+BigInt(q+1));
  assert.equal(tri2(A),t);assert.equal(tri2(D),t);assert.equal(count(A,D),4);
 }
}
for(let n=1n;n<=25n;n++)assert.equal(H(n),H0(n));
const b=11875n;
assert.equal(H(b),59022717156438225283n);
assert.ok(F(b-1n)<0n);assert.ok(co(F,b).every(v=>v>0n));
assert.ok(co(x=>H(x+1n)-H(x),b).every(v=>v>=0n));
console.log("Verified every four-arc increment for B=2,...,6; quartic overlap certificate passed");

function squareGraph(n){
 const adj=Array.from({length:n},()=>[]);
 for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)if(Number.isInteger(Math.sqrt(i+j))){adj[i-1].push(j-1);adj[j-1].push(i-1);}
 return adj;
}
function ham(n,cycle){
 const a=squareGraph(n);
 if(a.some(v=>v.length<(cycle?2:1)))return null;
 const deg1=a.flatMap((v,i)=>v.length===1?[i]:[]);
 if(!cycle&&deg1.length>2)return null;
 const starts=cycle?[a.reduce((j,v,i)=>v.length<a[j].length?i:j,0)]:deg1.length?[deg1[0]]:a.map((_,i)=>i);
 for(const start of starts){
  const used=Array(n).fill(false),path=[start];used[start]=true;
  function go(v){
   if(path.length===n)return !cycle||a[v].includes(start);
   let ends=0;
   for(let i=0;i<n;i++)if(!used[i]){
     const d=a[i].filter(w=>!used[w]||w===v||(cycle&&w===start)).length;
     if(!d)return false;
     if(d===1&&(cycle||++ends>1))return false;
   }
   for(let w of a[v])if(!used[w]){
     used[w]=true;path.push(w);
     if(go(w))return true;
     path.pop();used[w]=false;
   }
   return false;
  }
  if(go(start))return path.map(x=>x+1);
 }
 return null;
}
const paths=[],cycles=[];
for(let n=2;n<=32;n++){if(ham(n,false))paths.push(n);if(n>=3&&ham(n,true))cycles.push(n);}

assert.equal(paths.join(","),"15,16,17,23,25,26,27,28,29,30,31,32");
assert.equal(cycles.join(","),"32");
function HP(A){const n=A.length,D=new Uint32Array(n*(1<<n));for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let m=1;m<(1<<n);m++)for(let i=0;i<n;i++)if(D[m*n+i])for(let j=0;j<n;j++)if(((A[i]>>j)&1)&&!(m>>j&1))D[(m|1<<j)*n+j]+=D[m*n+i];return D.slice(-n).reduce((a,b)=>a+b,0);}
const R=[102,252,248,241,225,192,128,1];
const flip=(A,i,j)=>A.map((x,k)=>k===i?x^(1<<j):k===j?x^(1<<i):x);
assert.equal([R,flip(R,0,4),flip(R,0,3),flip(flip(R,0,4),0,3)].map(HP).join(","),"63,61,69,65");
console.log("Verified square-sum prefix and the 63-path tournament's flip square");
