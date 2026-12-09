// node replay.js
function check(x){if(!x)throw Error("check failed")}
const mod=(x,m)=>(x%m+m)%m, mods=(a,m)=>a.map((x,i)=>mod(x,m[i]));
const bin=x=>x.toString(2), rc=w=>[...w].reverse().map(c=>1-Number(c)).join("");
function scan(w,m=Number.MAX_SAFE_INTEGER-1){let x=0,f=0;for(const c of w){if(c==="0")f=(f+x+x%2)%m; x=(2*x+Number(c))%m}return [x,f]}
const f=t=>scan(bin(t))[1], F=(u,w)=>1+2*u*w+f(u)+f(w)+u+u%2;
function gen(P,k,m,h){
 let r=1;if(m>1){for(let a=2%m;a!==1;a=2*a%m)r++}
 const n=(2**k)*m;
 P+="1";
 if(m>1){
  const [t0,f0]=scan(P,2*m);
  const starts=[[[(t0+1)%m,f0%m,0],""]],seen=new Set([String(starts[0][0])]);
  let found=false;
  for(let i=0;i<starts.length;i++){
   const [[x,f,c],w]=starts[i];
   if(x===1&&f===mod(h-1,m)&&c===0){P+=w+"1".repeat(3*m*m*r-w.length);found=true;break}
   const moves=[[2*x,f,c+1],[4*x-2,f+x,c+2],[8*x-6,f+3*x-2,c+3]];
   for(let j=0;j<3;j++){
    const key=mods(moves[j],[m,m,r]);
    if(!seen.has(String(key))){starts.push([key,w+["1","01","001"][j]]);seen.add(String(key))}
   }
  }
  check(found)
 }
 P+="0".repeat(k);
 const [t0,h0]=scan(P,n);check(t0===0&&h0%m===h%m);
 let jmask=0;while(mod(-2*m*jmask-(h-h0),2**k)!==0){jmask++;check(jmask<2**(k-1))}
 for(let j=1;j<k;j++){
  let L=k;while((j+L+2)%r)L++;
  const V="1"+"0".repeat(j)+"1"+"0".repeat(L);
  P+=((jmask>>(j-1))&1?V:"0".repeat(V.length)).repeat(m)
 }
 const [a,b]=scan(P,n);check(a===0&&b===h);
 return P
}
function arcDP(w){
 const n=w.length+1,last=n-1,M=(1<<n)-1,out=[];
 for(let i=0;i<last;i++)out[i]=((1<<last)-(1<<(i+1)))|((w[i]==="0")<<last);
 out[last]=[...w].reduce((v,b,i)=>v+(Number(b)<<i),0);
 const dp=new Float64Array((M+1)*n);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let S=1;S<=M;S++)for(let i=0;i<n;i++)if(dp[S*n+i]){
  for(let p=out[i]&~S;p;p&=p-1){const j=31-Math.clz32(p&-p);dp[(S|1<<j)*n+j]+=dp[S*n+i]}
 }
 return dp.slice(M*n).reduce((a,b)=>a+b,0)
}
let direct=0,seams=0;
for(let l=1;l<=9;l++)for(let j=0;j<2**l;j++){
 const w=bin(j).padStart(l,"0");check(arcDP(w)===scan(w)[1]+1);direct++;
}
for(const [k,m] of [[2,1],[3,3],[5,1],[2,5],[3,7],[4,9],[2,15],[2,19],[2,37]]){
 const n=(2**k)*m;
 for(const P of ["1","1011","11010101"])for(const d of [1,2,3,7,14,19,37,63,89]){
  let S=d;while(S%8!==1&&S%8!==3)S++;
  const a=2*(S-d),p=2*S;
  for(const rho of [1,3,n-3,n-1]){
   const b=[p,p-1].find(x=>F(a,x)%4===rho%4);
   check(b!==undefined && b+b%2-a===2*d);
   let h=0;while(mod(F(a,b)+2*h-rho,n)!==0){h+=2;check(h<n)}
   const T=gen(P,k,m,h),s=bin(p).length;
   const L=T+bin(a).padStart(s,"0"),R=rc(T+bin(b).padStart(s,"0"));
   const W0=L+"0"+R,W1=L+"1"+R;
   const x=scan(W0,n)[1],y=scan(W1,n)[1];
   check(mod(x+1,n)===rho&&mod(y-x,n)===2*d%n);
   check(L.startsWith(P)&&R.endsWith(rc(P))&&W0[0]==="1"&&W0.endsWith("0"));
   if(W0.length<24)check(scan(W1)[1]-scan(W0)[1]===2*d);
   seams++
  }
 }
}
console.log(direct+" direct subset-DP comparisons; "+seams+" fixed-prefix physical seams.");
