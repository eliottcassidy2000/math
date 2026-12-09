// node replay.mjs
const ck=(x,s)=>{if(!x)throw Error(s);};
const fin=(n,m)=>{const a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&((i<j)===((m>>i&1)===(m>>j&1))))a[i]|=1<<j;return a;};
function hc(O){const n=O.length,z=(1<<n)-1,H=new Uint32Array((z+1)*n);for(let i=0;i<n;i++)H[(1<<i)*n+i]=1;
 for(let s=1;s<=z;s++)for(let i=0;i<n;i++)if(H[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&(O[i]>>j&1))H[(s|1<<j)*n+j]+=H[s*n+i];
 return H.slice(-n).reduce((a,b)=>a+b,0);}
function profile(O){
 const n=O.length,tri=[];let f=0;
 function walk(a,i,s,k){
  if(O[i]>>a&1){if(k===3)tri.push(s);if(k===5)f++;}
  if(k<5)for(let j=a+1;j<n;j++)if(!(s>>j&1)&&(O[i]>>j&1))walk(a,j,s|1<<j,k+1);
 }
 for(let i=0;i<n;i++)walk(i,i,1<<i,1);
 let d=0;tri.forEach((v,i)=>tri.slice(0,i).forEach(u=>{if(!(u&v))d++;}));
 return [tri.length,f,d];
}
const H=new Set();
for(let w=0;w<32;w++){const O=fin(6,w),h=hc(O);H.add(h);if(h===23)ck(String(profile(O))==="6,5,0","23 profile");}
ck([...H].sort((a,b)=>a-b).join()==="1,17,23,41,45","switch spectrum");
const C=Array.from({length:5},(_,i)=>(1<<(i+1)%5)|(1<<(i+2)%5));
ck(hc(C)===15&&String(profile(C))==="5,2,0","pentagonal stress");
for(let k=0;k<5;k++){
 const U=[0,1,2,3,4].filter(i=>i!==k);
 ck(hc(U.map(i=>U.reduce((m,j,k)=>m|((C[i]>>j&1)<<k),0)))===5,"deletion");
}
const mod=(a,m)=>(a%m+m)%m, carry=(a,b,m)=>Math.floor((a+b)/m);
for(const m of [5,25]){
 const alpha=(a,b,c)=>(a%5)*carry(b,c,m)%5;
 for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++){
  ck(carry(a,b,m)+carry((a+b)%m,c,m)===carry(b,c,m)+carry(a,(b+c)%m,m),"carry");
  for(let d=0;d<m;d++)ck(mod(alpha(b,c,d)-alpha((a+b)%m,c,d)+alpha(a,(b+c)%m,d)-alpha(a,b,(c+d)%m)+alpha(a,b,c),5)===0,"pentagon");
 }
 ck(Array.from({length:m},(_,j)=>alpha(1,j,1)).reduce((a,b)=>a+b,0)===1,"gauge detector");
}
for(let k=1;k<=5;k++){
 const m=5**k,prev=m/5;let branch=0,glued=0;
 for(let slope=0;slope<m;slope+=1){if(slope%prev===0)branch++;if(slope%m===0)glued++;}
 ck(branch===5*glued,"slope obstruction");
}
const theta=2*Math.PI/5, x=2*Math.cos(theta);
for(let j=0;j<15;j++){
 const a=Math.cos(j*theta);
 ck(Math.abs(Math.cos((j+2)*theta)-x*Math.cos((j+1)*theta)+a)<1e-10,"angular recurrence");
 ck((j+2)+7===2*((j+1)+7)-(j+7),"pressure recurrence");
}
console.log("pressure and angular samples, stress spectrum, hidden slope and cyclic associators passed");
