const S=[null], E=[], keys=new Map([["_",0]]);
function id(t){const k=t.join(",");if(!keys.has(k)){keys.set(k,S.length);S.push(t);}return keys.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,C,D]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+D,y=z&1,G=xp^x;
  if(S[i]&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
  row.push([x,id([x,u,e,y,(C+x+e)>>1,(z-y)/2])]);
 }
}
const cross=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s,g=x^1,z=u+D;
 return BigInt(!(C||z<0||u&&g!==0||e&&g!==1||y&&g!==(1^z)));
});
const panel=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s;return BigInt(u+D===0&&(!(u||e||y)||x===1));
});
const delta=cross.map((x,i)=>x-panel[i]);
const T=(v,b)=>E.map(r=>r.reduce((z,[x,j])=>z+(b===undefined||b===x?v[j]:0n),0n));

function profile(A,B,h){
 const n=A.length, p=[0n],q=[0n],u=[0n];
 const cap=A.map((x,i)=>x<B[i]?x:B[i]); const left=cap.slice();
 for(let i=0;i<n;i++){p.push(p[i]+A[i]);q.push(q[i]+B[i]);u.push(u[i]+cap[i]);if(p[i+1]<q[i+1])throw Error("CDF");}
 if(p[n]!==q[n])throw Error("mass");
 const tree=Array(n+1).fill(0n),prev=Array.from({length:n+1},(_,i)=>i);
 function find(i){let j=i;while(prev[j]!==j)j=prev[j];while(prev[i]!==i){const z=prev[i];prev[i]=j;i=z;}return j;}
 function add(i,z){for(;i<=n;i+=i&-i)tree[i]+=z;}
 function sum(i){let z=0n;for(;i;i-=i&-i)z+=tree[i];return z;}
 for(let i=1;i<=n;i++)if(!left[i-1])prev[i]=find(i-1);
 for(let i=-1;i<n;i++){
   const a=i+1,b=Math.min(n,i+h+1),margin=q[b]-p[a];if(margin<0n)return null;
   let need=u[b]-u[a]-margin-sum(b)+sum(a);
   while(need>0n){const j=find(b);if(j<=a)throw Error("missing capacity");
    const z=need<left[j-1]?need:left[j-1];left[j-1]-=z;add(j,z);need-=z;
    if(!left[j-1])prev[j]=find(j-1);
   }
 }
 return p[n]-u[n]+sum(n);
}

function hist(k){
 let A=[cross],B=[panel];
 for(let j=0;j<k;j++){A=A.flatMap(v=>[T(v,0),T(v,1)]);B=B.flatMap(v=>[T(v,0),T(v,1)]);}
 return [A.map(v=>v[0]),B.map(v=>v[0])];
}
function brute(A,B,h){
 let U=[],V=[];for(let i=0;i<A.length;i++){for(let j=0n;j<A[i];j++)U.push(i);for(let j=0n;j<B[i];j++)V.push(i);}
 let best=Infinity, used=new Set();
 function rec(i,c){if(c>=best)return;if(i===U.length){best=c;return;}for(let j=0;j<V.length;j++)if(!used.has(j)&&Math.abs(U[i]-V[j])<=h){used.add(j);rec(i+1,c+(U[i]!==V[j]));used.delete(j);}}
 rec(0,0);return best===Infinity?null:BigInt(best);
}
const N=5,lists=[];
for(let a=0;a<N;a++)for(let b=a;b<N;b++)for(let c=b;c<N;c++)for(let d=c;d<N;d++)lists.push([a,b,c,d]);
const H=seq=>Array.from({length:N},(_,i)=>BigInt(seq.filter(x=>x===i).length));
let checked=0;
for(const a of lists)for(const b of lists)if(a.every((x,i)=>x<=b[i]))for(let h=0;h<N;h++){
 if(profile(H(a),H(b),h)!==brute(H(a),H(b),h))throw Error("brute");checked++;
}
console.log({checked});
for(const [k,hs] of [[3,[0,1,2,3]],[4,[1,2,3,4,5,6]],[10,[142,143,160,192,224,256,288,320,343,350]],[14,[2287,2290,2300,2400,2800,3200,4000,5000,5481,5500]]]){
 const [a,b]=hist(k),C=a.reduce((x,y)=>x+y,0n);console.log(k,String(C),hs.map(h=>[h,String(profile(a,b,h)),Number(profile(a,b,h))/Number(C)]));
}
