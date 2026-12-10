
const K=[5,-5,27,-22,1,-1,6,-6,5,-4,29,-20,1,-1,7,-6], I=K.map((_,i)=>+(i%5===0));
const mod=(x,p)=>(x%p+p)%p, gcd=(a,b)=>b?gcd(b,a%b):a;
function mul(A,B,p){return A.map((_,j)=>{let s=0;for(let k=0;k<4;k++)s+=A[4*(j>>2)+k]*B[4*k+j%4];return mod(s,p);});}
function power(t,p){let A=K,B=I;for(;t;t=Math.floor(t/2),A=mul(A,A,p))if(t%2)B=mul(A,B,p);return B;}
function vec(M,x,p){const [a,b,c,d]=x;return [0,4,8,12].map(i=>mod(M[i]*a+M[i+1]*b+M[i+2]*c+M[i+3]*d,p));}
function factors(n){let s=[];for(let d=2;d*d<=n;d++)if(n%d===0){s.push(d);while(n%d===0)n/=d;}if(n>1)s.push(n);return s;}
function check(p,t,g,cap,seed){
 const J=power(g,p), D=power(t,p*p).slice(0,4).map((z,i)=>mod((z-I[i])/p,p));
 const squares=new Uint8Array(p);for(let i=1;i<p;i++)squares[i*i%p]=1;
 const n=gcd(t/g,p-1), target=n===p-1?3:n===(p-1)/2?7:0, bad=[], masks=[];
 let maximum=0;
 for(let a=0,x=seed;a<g;a++,x=vec(K,x,p)){
  const bit=target?null:new Uint8Array(p);let [r,s,w,z]=x,found=0,j=0;
  const [A,B,C,E,F,G,H,L,M,N,O,P,Q,R,S,T]=J,[d0,d1,d2,d3]=D;
  for(;j<cap&&(target?found!==target:found<p);j++){
   if(target){const m=r===0?1:squares[r]?2:4;if(!(found&m)&&(d0*r+d1*s+d2*w+d3*z)%p)found|=m;}
   else if(!bit[r]&&(d0*r+d1*s+d2*w+d3*z)%p){bit[r]=1;found++;}
   const rr=(A*r+B*s+C*w+E*z)%p,ss=(F*r+G*s+H*w+L*z)%p,ww=(M*r+N*s+O*w+P*z)%p;z=(Q*r+R*s+S*w+T*z)%p;r=rr;s=ss;w=ww;
  }
  maximum=Math.max(maximum,j);
  if(found!==(target||p))bad.push([a,found]);
  masks.push(found);
 }
 return {maximum,bad,masks};
}
const rows=[[3,26,2,13],[5,40,8,5],[37,124944,48,2603],[41,34460,20,1723],[53,148876,52,2863],
 [509,67122964560,240],[653,181824635280,240],[691,37998017560,40],[1031,1129886087520,480],
 [1283,677402248980,60],[1579,1036041780680,40],[1811,537828491892,12],[1831,3746555086240,160],
 [131,147249960,1560,1600],[433,1952895840,3360,6250],[563,16744891160,11240,8400],
 [383,21517662720,7680,4600,64],[479,17547724160,640,4600,4]];
const need=[[ [33],[13] ],[[5],[25]]];
const old=new Set([2]), log=[];
for(const [p,t,g,cap,s] of rows){
 if(power(t,p).join()!==I.join()||old.has(p)||t%g)throw ["period",p];
 let d=t;
 for(const f of factors(t))if(!old.has(f))while(d%f===0)d/=f;
 if(d!==g)throw ["overlap",p,d];
 old.add(p);for(const f of factors(t))old.add(f);
 if(s){
  const n=(p-1)/2;
  if(factors(n).length!==1||factors(n)[0]!==n||s===1||(t/n)%g||
      power(t/n,p).join()!==I.map(z=>s*z).join())throw ["scalar",p];
 }
}
for(let k=0;k<=1;k++){
 const seed=[1,0,4*2**k,1], H=[];let x=seed;
 for(let j=0;j<80;j++,x=vec(K,x,128))H.push(x[0]);
 if(new Set(H.slice(32,48).map(v=>v%32)).size!==16||H.some(v=>!(v%2)))throw ["dyadic image",k];
 for(let j=32;j<48;j++)if(mod(H[j+16]-H[j],64)!==32||mod(H[j+32]-2*H[j+16]+H[j],128))throw ["dyadic differences",k,j];
 let out=[];
 for(const [p,t,g,cap,s] of rows){
  if(!cap)continue;  // Cauchy's seed-independent Gauss bound at the eight large clocks
  const {maximum,bad}=check(p,t,g,cap,seed.map(z=>z%p));
  if(!s&&bad.length)throw ["old hole",k,p,bad.slice(0,2)];
  if(s){
   const forced=[...new Set(bad.map(([a])=>H[32+a%32]%64))].sort((a,b)=>a-b);
   if(bad.some(([a,m])=>m!==6)||forced.join()!==need[k][+(p===479)].join())throw ["new hole",k,p,forced];
  }
  out.push([p,maximum,bad.length]);
 }
 log.push([k,out]);
}
console.log(JSON.stringify(log));
