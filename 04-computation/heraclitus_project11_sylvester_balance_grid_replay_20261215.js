function replay(){
let rows=0,edges=0,cutoffs=0,tight=0;
for(let M=1;M<=20;M++)for(let s=1;s<=40;s++)for(let W=1;W<=20;W++){
 const N=M*s,t=Math.floor(N/W);
 for(let a=0;a<=Math.min(t,16);a++)for(let b=0;b<=Math.min(t,16);b++){
  const d=a+b;if(!d)continue;
  const k=Math.min(d,Math.ceil(s/W)),S=k*s-W*k*(k-1)/2,U=d*N-a*b*W;
  if(S<=0||U*(s+W)>2*M*M*s*S)throw Error([M,s,W,a,b,U,S]);
  rows++;
  if(U*(s+W)===2*M*M*s*S)tight++;
 }
 const d=2*N, S=s*(s+1)/2;
 if((d*N-N*N)*(s+1)!==2*M*M*s*S)throw Error('sharpness');
 edges++;
}
function fac(n){let a=1n;for(let j=2;j<=n;j++)a*=BigInt(j);return a;}
function bounds(h,M){let r=0n,u=0n,x=M,y=M;for(let j=0;j<h;j++){r+=2n*x;u+=2n*y;x=8n*(2n*x+1n)**2n;y=8n*y*y;}return [r,u];}
for(let d=1;d<=12;d++)for(let n=1;d*n<=12;n++)for(let m=1;m<=40;m++){
 let M=BigInt(m),[r,u]=bounds(d*n,M),f=fac(n-1)*(2n*BigInt(d*n)*M+1n)**BigInt(n);
 if((r<f)!==(d===1&&n===1)||(u<f)!==(d===1&&n<=2))throw Error([d,n,m,r,u,f]);
 if(n===2&&d===1&&f-u!==6n*M+1n)throw Error('gap');
 cutoffs++;
}
return {rows,edges,cutoffs,tight};
}
console.log(replay());
