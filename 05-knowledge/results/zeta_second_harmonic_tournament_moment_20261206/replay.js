'use strict';
const cis=t=>[Math.cos(t),Math.sin(t)];
const add=(u,v)=>u.map((x,i)=>x+v[i]), conj=([a,b])=>[a,-b];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], norm=u=>Math.hypot(...u);
const det=([a,b],[c,d])=>a*d-b*c, sum=u=>u.reduce(add,[0,0]),scale=(u,s)=>u.map(x=>s*x);
function gcd(a,b){return b?gcd(b,a%b):a;}
function muPhi(h){let n=h,mu=1,phi=h;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;mu=-mu;phi=phi/p*(p-1);if(n%p===0)return [0,1];}if(n>1){mu=-mu;phi=phi/n*(n-1);}return [mu,phi];}
function probe(gamma,y){
 let out=[0,0];
 for(let h=1;h<=y;h++){const [mu,phi]=muPhi(h);if(!mu)continue;
 for(let k=1;k<=y;k++)if(gcd(h,k)===1)out=add(out,scale(cis(gamma*Math.log(h/k)),-mu*Math.sqrt(h/k)/(2*Math.PI*phi)));
 }return out;
}
function diagnostics(v,p){
 const H=sum(v.map(z=>mul(z,z))), A=sum(v.map((z,i)=>mul(z,conj(p[i])))), B=sum(v.map((z,i)=>mul(z,p[i])));
 const D=p.reduce((s,z)=>s+norm(z)**2,0), E=sum(p.map(z=>mul(z,z)));
 return {H,A,B,D,E,bound:D?v.length-(norm(A)-norm(B))**2/(D+norm(E)):v.length};
}
function encode(rows,y,x=1){
 const v=[],p=[];
 for(const {gamma,theta} of rows){const w=cis(gamma*Math.log(x)/2);v.push(mul(cis(-2*theta),w));p.push(mul(probe(gamma,y),w));}
 return {v,p,edge:(i,j)=>det(v[i],v[j]),probeEdge:(i,j)=>det(p[i],p[j]),...diagnostics(v,p)};
}
function dp(n,M){
 const a=(i,j)=>i===0?!M.includes(j):j===0?M.includes(i):i<j;
 const f=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)f[1<<i][i]=1;
 for(let m=1;m<f.length;m++)for(let i=0;i<n;i++)if(f[m][i])for(let j=0;j<n;j++)
 if(!(m>>j&1)&&a(i,j))f[m|1<<j][j]+=f[m][i];
 return f.at(-1).reduce((x,y)=>x+y);
}
function close(a,b,t=1){if(Math.abs(a-b)>1e-9*Math.max(t,1,Math.abs(b)))throw Error(a+' != '+b);}
function check(v,p){
 const n=v.length,{H,A,B,D,E,bound}=diagnostics(v,p);
 let s=0,c=0,r=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const a=det(v[i],v[j]),b=det(p[i],p[j]);s+=a*a;c+=a*b;r+=b*b;
 }
 close(n*n-4*s,norm(H)**2,n*n);close(4*c,norm(A)**2-norm(B)**2,n*D);close(4*r,D*D-norm(E)**2,D*D);
 if(norm(H)>bound+1e-8)throw Error('bound');
}
function main(){
 const w=encode([14.1,21.0,25.0,30.4,32.9,37.6].map((gamma,i)=>({gamma,theta:gamma*gamma/13+i/5})),8,6/5);
 check(w.v,w.p); // synthetic angles
 for(let j=0;j<60;j++){const v=Array.from({length:7},(_,i)=>cis(Math.cos(i*j+j)*9));
 check(v,v.map((z,i)=>scale(j%7?cis(Math.sin(i*j+1)*7):[1,0],(1+i)/7)));}
 for(const [n,M,h] of [[6,[2,3,5],15],[6,[2,3,4,5],17],[8,[3,7],61],[8,[3,4,7],63]])close(dp(n,M),h);
 for(let q=3;q<170;q+=2)for(const L of [15,61]){
 const U=L+2,v=[],p=[],f=k=>Number(k%q===0);
 for(let r=0;r<q;r++)for(const s of [L,U]){v.push(cis(2*Math.PI*(s*r%q)/q));p.push(cis(2*Math.PI*(L*r%q)/q));}
 const z=diagnostics(v,p);close(z.A[0],q);close(z.B[0],q*(f(2*L)+f(L+U)));close(z.E[0],2*q*f(2*L));close(z.H[0],q*(f(2*L)+f(2*U)));close(z.D,2*q);check(v,p);
 }
 console.log('Phase identities, regression, switch counts and both resonance tables checked.');
}
if(typeof module!=='undefined'){module.exports={encode,probe,diagnostics};if(require.main===module)main();}else main();
