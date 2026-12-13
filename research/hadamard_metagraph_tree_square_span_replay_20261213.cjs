function solve(n,M) {
 const ds=Array.from({length:n-1},(_,i)=>i+1), ed=ds.map(d=>{
 const a=[];for(let x=1;x+d<=M;x++){const sum=2*x+d;if(Math.round(Math.sqrt(sum))**2===sum)a.push([x,x+d,d]);}return a;
 }).sort((a,b)=>a.length-b.length);
 if(ed.some(a=>!a.length))return null;
 const out=[];
 function f(i,mark,used){
  if(i===ed.length)return out.slice();
  const root=x=>{while(mark.has(x)&&mark.get(x)!==x)x=mark.get(x);return x;};
  for(const e of ed[i]){
   const [a,b]=e, A=root(a),B=root(b);
   if(A===B||used+!mark.has(a)+!mark.has(b)>n)continue;
   const z=new Map(mark);if(!z.has(a))z.set(a,a);if(!z.has(b))z.set(b,b);
   z.set(A,B);out.push(e);
   const ans=f(i+1,z,z.size);if(ans)return ans;out.pop();
  }
  return null;
 }
 return f(0,new Map(),0);
}

function solvePath(n,M) {
 const ds=Array.from({length:n-1},(_,i)=>i+1), ed=ds.map(d=>{
 const a=[];for(let x=1;x+d<=M;x++){const sum=2*x+d;if(Math.round(Math.sqrt(sum))**2===sum)a.push([x,x+d,d]);}return a;
 }).sort((a,b)=>a.length-b.length);
 if(ed.some(a=>!a.length))return null;
 const out=[],deg=new Uint16Array(M+1);
 function f(i,mark,used){
  if(i===ed.length)return out.slice();
  const root=x=>{while(mark.has(x)&&mark.get(x)!==x)x=mark.get(x);return x;};
  for(const e of ed[i]){
   const [a,b]=e, A=root(a),B=root(b);
   if(deg[a]===2||deg[b]===2||A===B||used+!mark.has(a)+!mark.has(b)>n)continue;
   const z=new Map(mark);if(!z.has(a))z.set(a,a);if(!z.has(b))z.set(b,b);
   z.set(A,B);out.push(e);deg[a]++;deg[b]++;
   const ans=f(i+1,z,z.size);if(ans)return ans;out.pop();deg[a]--;deg[b]--;
  }
  return null;
 }
 return f(0,new Map(),0);
}

function build(m){
 const Tar=k=>k*(k+1)/2, A=(1-m)/2,B=(3*m-1)/2;
 const [K,L]=[5*m-3,3*m-2];
 const x=(k,b)=>Tar(k)+(k%2?-1:1)*b;
 const P=[];for(let k=L;k>m;k--)P.push(x(k,B));
 for(let k=m-1;k<=K;k++)P.push(x(k,A));
 const dif=P.slice(1).map((x,i)=>Math.abs(x-P[i])).sort((a,b)=>a-b);
 return {n:P.length,min:Math.min(...P),max:Math.max(...P),unique:new Set(P).size,grace:dif.every((d,i)=>d===i+1),squares:P.slice(1).every((x,i)=>Math.sqrt(x+P[i])%1===0),P};
}

const cap=n=>Math.floor(((n-2)**2-1)/2)+n*(n-1)/2;
for(let n=3;n<=10;n++)if(solve(n,cap(n)))throw Error("smaller tree "+n);
if(solve(11,20)||!solve(11,21))throw Error("tree minimum height");
for(let n=11;n<=14;n++)if(solvePath(n,cap(n)))throw Error("smaller path "+n);
if(solvePath(15,76)||!solvePath(15,77))throw Error("path minimum height");
for(let r=1;r<=200;r++){const z=build(2*r+1);if(z.n!==12*r+3||z.unique!==z.n||!z.grace||!z.squares)throw Error("family "+r);}
console.log("finite tree minimum 11 (height 21); finite path minimum 15 (height 77); 200 family checks");
