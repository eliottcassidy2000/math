
const A=(b,m)=>{if(!b)throw Error(m)},abs=n=>n<0n?-n:n;
const norm=([x,y])=>x*x+y*y, conj=([x,y])=>[x,-y],mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u];
const sub=([a,b],[c,d])=>[a-c,b-d];
const round=(n,d)=>n<0n?-round(-n,d):(2n*n+d)/(2n*d);
function div(z,w){const p=mul(z,conj(w)),d=norm(w);return p.map(x=>round(x,d));}
function gc(z,w){while(norm(w)){[z,w]=[w,sub(z,mul(w,div(z,w)))];}return z;}
function normalize([x,y]){return (x%2n?[x,y]:[-y,x]);}
function v(n){let d=0;n=abs(n);while(n&&n%2n===0n){d++;n/=2n;}return d;}
function base(n,p){
 const E=2n**BigInt(n-1),M=2n**E,N=1n+M*M;
 const g=[1n,M], u=normalize(gc(g,[p,0n])), w=normalize(div(g,u));
 A(mul(u,w).every((x,i)=>x===g[i])&&norm(u)===p&&norm(w)===N/p,"factor pairing");
 const z=mul(conj(u),w),d=Math.min(v(u[1]),v(w[1]));
 A(norm(z)===N&&v(z[1])===d+1&&BigInt(d+1)<=E/2n,"band");
 const [x,y]=z,tri=[abs(x*x-y*y),abs(2n*x*y),N];
 return {u:u.map(String),w:w.map(String),alternative:z.map(x=>String(abs(x))),d,triples:tri.map(String)};
}
A((2n**7n*5n+1n)===641n&&(5n**4n+2n**4n)===641n&&((2n**32n+1n)%641n===0n),"Euler identity");
function qmul(a,b){
 const [x,y,z,t]=a,[e,f,g,h]=b;
 return [x*e-y*f-z*g-t*h,x*f+y*e+z*h-t*g,x*g-y*h+z*e+t*f,x*h+y*g-z*f+t*e];
}
const I=[0,1,0,0],J=[0,0,1,0],K=[0,0,0,1],minus=x=>x.map(a=>a===0?0:-a);
A(qmul(I,J).join()===K.join()&&qmul(J,I).join()===minus(K).join(),"quaternion phases");
const masks=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)masks.push((1<<i)|(1<<j));
const fibers=[0,0,0,0,0];for(let i=0;i<masks.length;i++)for(let j=i+1;j<masks.length;j++)if(!(masks[i]&masks[j])){
 const omitted=31^(masks[i]|masks[j]);fibers[Math.log2(omitted)]++;
}
A(fibers.join()==="3,3,3,3,3","Petersen omitted-label branches");
console.log({F5:base(5,641n),F6:base(6,274177n),F7:base(7,59649589127497217n),fibers});
