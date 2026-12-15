const abs=x=>x<0n?-x:x;
const I=[1n,0n,0n,1n], adj=([a,b,c,d])=>[d,-b,-c,a], det=([a,b,c,d])=>a*d-b*c;
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const sub=(a,b)=>a.map((x,i)=>x-b[i]), gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const mod=(a,n)=>(a%n+n)%n;
function bez(a,b){if(!b)return [a,1n,0n];const [g,x,y]=bez(b,a%b);return[g,y,x-(a/b)*y];}
function crt(a,m,b,n){return mod(a+m*mod((b-a)*bez(m,n)[1],n),m*n);}
function line(A){const v=adj(A), d=abs(det(A)), rays=[[v[0],v[2]],[v[1],v[3]],[v[0]+v[1],v[2]+v[3]]];
 const hit=rays.find(([x,y])=>gcd(gcd(x,y),d)===1n);if(!hit)throw Error("no line");return hit;}
function base(P,Q){const m=det(P),n=det(Q),u=line(P),v=line(Q),N=m*n;
 let x=crt(u[0],m,v[0],n),y=crt(u[1],m,v[1],n);if(y===0n)y=N;
 while(gcd(x,y)!==1n)x+=N;const [g,s,t]=bez(x,y);if(g!==1n)throw Error("gcd");
 return[x,-t,y,s];}
function test(p,q) {
 p=BigInt(p);q=BigInt(q);
 const A=[0n,-p*q,1n,0n],B=[0n,-q,p,0n],P=sub(I,A),R=sub(I,B);
 const H=mul(base(R,B),adj(base(P,A)));
 for(const [L,M] of [[R,P],[B,A]]){
  const g=mul(mul(L,H),adj(M)), d=det(M);
  if(g.some(x=>x%d)||det(g.map(x=>x/d))!==1n)throw Error("three-mark lift");
 }
 let best=null, checks=0;
 for(let u=-8n;u<=8n;u++)for(let v=-8n;v<=8n;v++){
   let G=[u,-q*v,v,p*u];if(String(mul(G,A))!==String(mul(B,G))||det(G)!==p*u*u+q*v*v)throw Error("transporter");
   if(det(G)>0n&&(best===null||det(G)<best))best=det(G);
 }
 if(best!==p)throw Error("min");
 for(let N=2n;N<=512n;N++) {
  let u=1n,v=0n;if(N%p===0n){u=p;v=N;while(v%p===0n)v/=p}
  if(gcd(p*u*u+q*v*v,N)!==1n)throw Error("local comparison");checks++;
 }
 return checks;
}
const ps=[5,13,17,29,37,41,53,61,73,89,97];let pairs=0,checks=0;
for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++){checks+=test(ps[i],ps[j]);pairs++}
console.log({pairs,checks,integerQuadraticChecks:pairs*289,leastFullGlobalIndex:25});