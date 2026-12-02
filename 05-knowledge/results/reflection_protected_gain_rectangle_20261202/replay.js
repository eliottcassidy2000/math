'use strict';
const ok=(p,msg)=>{if(!p)throw Error(msg);};
const w=d=>d===1?2n:1n<<BigInt(d-1);
function words(m,X,Y){
 const L=2*m+7, b=Array(L+1).fill(0);
 b[0]=b[m+5]=1;
 for(let k=1;k<=m;k++){b[k]=Number((X>>BigInt(m-k))&1n);b[L-k]=Number((Y>>BigInt(m-k))&1n);}
 return Array.from({length:4},(_,s)=>{const c=b.slice();if(s&1){c[m+2]=1;c[m+5]=0;}if(s&2){c[m+3]=1;c[m+4]=1;}return c;});
}
function height(b){let h=1n;for(let j=0;j<b.length;j++)if(!b[j])for(let i=0;i<j;i++)if(b[i])h+=w(j-i);return h;}
function brute(b,cycle){
 const n=b.length+1,a=n-1,M=1<<n,mask=M-1,dp=new Float64Array(M*n);
 const arc=(i,j)=>i===a?b[j]===1:j===a?b[i]===0:i<j;
 if(cycle)dp[(1<<a)*n+a]=1;else for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(dp[s*n+i]){
  for(let j=0;j<n;j++)if(!(s&(1<<j))&&arc(i,j))dp[(s|(1<<j))*n+j]+=dp[s*n+i];
 }
 let total=0;for(let i=0;i<n;i++)if(!cycle||i!==a&&arc(i,a))total+=dp[mask*n+i];
 return total;
}
let boards=0;
function check(m,X,Y,direct){
 const T=words(m,X,Y),H=T.map(height), g=H[1]-H[0],h=H[2]-H[0];
 const a=21n<<BigInt(m+1),b=(3n<<BigInt(m+2))-6n;
 ok(g===a+14n*(X-Y)&&h===b-12n*(X+Y),'gain formula');
 ok(H[3]===H[0]+g+h,'independent gains');
 const D=(g-a)/14n,S=(b-h)/12n;
 ok((S+D)/2n===X&&(S-D)/2n===Y,'inverse');
 if(direct)for(let i=0;i<4;i++){ok(BigInt(brute(T[i],false))===H[i],'path DP');ok(brute(T[i],true)===1,'cycle DP');boards++;}
}
for(let m=1;m<=2;m++)for(let X=0n;X<1n<<BigInt(m);X++)for(let Y=0n;Y<1n<<BigInt(m);Y++)check(m,X,Y,true);
for(let m=3;m<=30;m++)for(let j=0n;j<40n;j++){
 const low=(1n<<BigInt(m))-1n;
 check(m,(123456789n*j*j+55667788n)&low,(291237031n*j+887733n)&low,false);
}
for(let u=-12n;u<=12n;u++) for(let v=-12n;v<=12n;v++){
 const abs=x=>x<0n?-x:x;
 let K=1n,m=1;while(K<=abs(u)+abs(v)){K*=2n;m++;}
 const H=words(m,K+v+u,K+v-u).map(height);
 ok(H[1]-H[0]===(21n<<BigInt(m+1))+28n*u&&H[2]-H[0]===-6n-24n*v,'universal affine compiler');
}
console.log(boards+' boards replayed by independent path/cycle DP; 1120 larger rectangles checked.');
