function scan(e,p){
const n=3*e+1,d=4*e;const M=x=>((x%p)+p)%p,I=x=>{let b=p,u=1,v=0;x=M(x);while(b){let q=Math.floor(x/b);[x,b]=[b,x-q*b];[u,v]=[v,u-q*v]}if(x!==1)throw Error('inv');return M(u);};
const H=k=>{let m=[1,0],h=Array(n+1),B=1;for(let j=1;j<n;j++)m.push(M(3*j*m[j-1]*I(3*j-2*k)));for(let j=0;j<=n;j++){h[n-j]=M(B*m[j]*((n-j)%2?-1:1));if(j<n)B=M(B*(n-j)*I(j+1));}return h;};
let f=H(d),g=H(d-1).map((v,j)=>M((e+2-3*j)*v));if(n%2){f.shift();g.shift();}
const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};trim(g);
while(g.length){const a=I(g.at(-1));while(f.length>=g.length){let r=f.length-g.length,c=M(f.at(-1)*a);for(let j=0;j<g.length;j++)f[r+j]=M(f[r+j]-c*g[j]);trim(f);}[f,g]=[g,f];}
return f;}
function run(e,p,x){
const d=4*e,n=3*e+1,mod=z=>(z%p+p)%p;
function inv(x){let b=p,u=1,v=0;x=mod(x);while(b){const q=Math.floor(x/b);[x,b]=[b,x-q*b];[u,v]=[v,u-q*v];}if(x!==1)throw Error('scalar');return mod(u);}
const sc=(k,[a,b])=>[mod(k*a),mod(k*b)],add=([a,b],[c,f])=>[mod(a+c),mod(b+f)],mul=([a,b],[c,f])=>[mod(a*c+b*f*x),mod(a*f+b*c)],Z=[0,0],A=[0,1],nz=([a,b])=>a!==0||b!==0;
const rinv=([a,b])=>sc(inv(a*a-x*b*b),[a,-b]);
const pow=(P,k)=>{let out=[[1,0]];for(let h=0;h<k;h++)out=pm(out,P);return out;};
const pm=(A,B)=>{let v=Array(A.length+B.length-1).fill(Z);A.forEach((a,i)=>B.forEach((b,j)=>v[i+j]=add(v[i+j],mul(a,b))));return v;};
const ps=(A,b)=>A.map(a=>typeof b==='number'?sc(b,a):mul(a,b)),pa=(...Ps)=>Array.from({length:Math.max(...Ps.map(p=>p.length))},(_,i)=>Ps.reduce((s,p)=>add(s,p[i]??Z),Z));
const deriv=A=>A.slice(1).map((x,i)=>sc(i+1,x)),br=(A,k,T,l)=>pa(ps(pm(T,deriv(A)),l),ps(pm(A,deriv(T)),-k));
function read(k,P,odd=false){let v=Array(k+2).fill(0);if(odd)v[2*k/3+1]=1;else v[0]=1;
for(let j=1;j<=k;j++){let coef=3*j-2*k;if(coef)v[j+1]=mod(3*j*v[j-1]*inv(coef));}
return P.reduce((u,p,j)=>add(u,sc(v[j]??0,p)),Z);}
function solve(k,P){let V=Array(k+1).fill(Z);for(let j=k+1;j>=1;j--){let f=add(P[j]??Z,sc(3*(j+1),V[j+1]??Z)),co=3*(j-1)-2*k;if(co)V[j-1]=sc(inv(co),f);else if(nz(f))throw Error('resonance');}
if(nz(add(P[0]??Z,sc(3,V[1]??Z))))throw Error('constant');return V;}
const u=[sc(-1,A),[1,0]],F=pow(u,n),V=solve(d,F),T2=[[-2,0]],W=solve(d-1,ps(deriv(V),4));
const mCol=pa(ps(pow(u,n-1),e),br(V,d,[Z,[-1,0]],1)),bCol=deriv(V),R=ps(br(W,d-1,T2,2),-1);
const k=d-2,a0=read(k,mCol),a1=read(k,mCol,true),b0=read(k,bCol),b1=read(k,bCol,true),r0=read(k,R),r1=read(k,R,true);
const sub=(a,b)=>add(a,sc(-1,b)),det=sub(mul(a0,b1),mul(a1,b0));
const M=mul(rinv(det),sub(mul(r0,b1),mul(r1,b0))),B=mul(rinv(det),sub(mul(a0,r1),mul(a1,r0))),T1=[B,sc(-1,M)];
const Z3=solve(k,pa(R,ps(mCol,sc(-1,M)),ps(bCol,sc(-1,B))));
function row(k,R,C){let d=read(k,C);let f=mul(read(k,R),rinv(d));return [solve(k,pa(R,ps(C,sc(-1,f)))),f];}
const [U,N]=row(d-3,ps(pa(br(Z3,d-2,T2,2),br(W,d-1,T1,1)),-1),ps(pow(u,n-2),e));
const [S,b]=row(d-4,pa(ps(pow(u,n-2),sc(e*(e-1)/2,mul(M,M))),ps(pa(br(U,d-3,T2,2),br(Z3,d-2,T1,1)),-1)),ps(pow(u,n-3),-1));
const last=pa(ps(pow(u,n-3),sc(e*(e-1),mul(M,N))),ps(pa(br(S,d-4,T2,2),br(U,d-3,T1,1)),-1));const end=[read(d-5,last),read(d-5,last,true)];
return {e,p,x,det,end,unit:end.some(([a,b])=>mod(a*a-x*b*b)!==0)};
}
const rows=[[5,101,45],[5,1093,861],[23,251,50],[23,1091,510],
 [26,619,337],[38,827,177],[41,337,24]];
for(const [e,p,x] of rows){
 const g=scan(e,p);
 if(g.length!==3 || g[1] || (g[0]+g[2]*x)%p)throw Error("pivot locus");
 const o=run(e,p,x);if(!o.unit)throw Error("surviving alternate pivot");
 console.log(o);
}