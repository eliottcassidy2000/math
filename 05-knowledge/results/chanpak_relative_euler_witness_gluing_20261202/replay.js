'use strict';

function board(n,b){
const A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b>>>=1)if(b&1)A[i]|=1<<j;else A[j]|=1<<i;return A;
}
function vals(A){
 const n=A.length,N=1<<n,E=new Int32Array(N*n),h=new Int32Array(N);h[0]=1;
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 for(let S=1;S<N;S++)for(let i=0;i<n;i++){
  let c=E[S*n+i];if(!c)continue;h[S]+=c;
  for(let f=A[i]&~S;f;f&=f-1){let j=31-Math.clz32(f&-f);E[(S|1<<j)*n+j]+=c;}
 }
 let Q=0,chi=0,f=Array(n+1).fill(0),bv=Array.from({length:n+1},()=>[]);
 for(let S=0;S<N;S++){
  Q+=h[S]*h[N-1-S];
  if(h[S]===1){let k=S.toString(2).replace(/0/g,'').length;f[k]++;bv[k].push(S);if(k)chi+=k%2?1:-1;}
 }
 return {H:h[N-1],Q,h,chi,f,bv};
}
function strong(A){const N=(1<<A.length)-1;let s;for(let i=0;i<A.length;i++){let p=1<<i;do{s=p;for(let j=0;j<A.length;j++)if(p>>j&1)p|=A[j];}while(s!==p);if(p!==N)return false;}return true;}

const ok=(b,m)=>{if(!b)throw Error(m);};
const A=[16,1,3,7,14],B=[20,1,2,7,14];
let v=[A,B].map(vals);
ok(v.every(x=>x.H===9&&x.Q===84),'same scalar profile');
ok(v.map(x=>x.chi).join()==='0,1'&&[A,B].every(strong),'different topology in strong boards');
function link(x){
 const n=31;return x.bv.map(s=>s.filter(y=>y&1).map(y=>y^1)).flat().sort((a,b)=>a-b);
}
ok(link(v[0]).join()==='0,2,4,6,8,10,12,14,16','isolated point and simplex');
ok(link(v[1]).join()==='0,2,4,8,10,12,16,20','three-edge path link in the alternate board');
function join(A,B){return A.map(x=>x|(((1<<B.length)-1)<<A.length)).concat(B.map(x=>x<<A.length));}
for(const T of [A,B])for(const W of [A,B]){
 const x=vals(join(T,W));
 ok(x.H===81&&x.Q===84*84,'cover profiles multiply in an ordinal sum');
}
const D=[];for(let a=0;a<=2;a++)for(let b=0;b<=1;b++)for(let c=0;c<=1;c++)if(a+b+c&&a+b+c<4)D.push([a,b,c]);
const lt=(a,b)=>a!==b&&a.every((x,i)=>x<=b[i]),str=a=>a.join(),r=a=>[2-a[0],1-a[2],1-a[1]];
const edges=[],tri=[];
for(const a of D)for(const b of D)if(lt(a,b)){edges.push([a,b]);for(const c of D)if(lt(b,c))tri.push([a,b,c]);}
const lev=[D.map(a=>[a]),edges,tri];
const count=ss=>ss.filter(S=>S.some(a=>a[0]===1)).length;
const fix=ss=>ss.filter(S=>S.map(a=>str(r(a))).sort().join(';')===S.map(str).sort().join(';'));
ok(lev.map(count).join()==='4,15,12','relative full-boundary cell counts');
ok(lev.map(ss=>count(fix(ss))).join()==='2,1,4','relative fixed-simplex counts');
console.log(JSON.stringify({profile:[9,84],chi:v.map(x=>x.chi),relative:lev.map(count),fixed:lev.map(ss=>count(fix(ss)))}));
