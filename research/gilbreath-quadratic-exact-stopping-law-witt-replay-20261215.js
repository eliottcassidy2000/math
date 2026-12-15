{
const pop=x=>{let z=0;while(x){x&=x-1n;z++;}return z;};
function solve(n,f,mode){
 const N=1<<n, all=(1n<<BigInt(N))-1n;
 const one=Array.from({length:N},(_,i)=>f(i)).reduce((z,v,i)=>v?z|1n<<BigInt(i):z,0n);
 let forms=[];
 for(let k=1;k<N;k++){
  if(mode==='interval'){let t=k;while(!(t&1))t>>=1;if(t&(t+1))continue;}
  let m=0n;
  for(let x=0;x<N;x++)if(pop(BigInt(x&k))&1)m|=1n<<BigInt(x);
  forms.push([k,m]);
 }
 let states=0;const memo=new Map();
 function rec(S){if(!S||!(S&one)||(S&one)===S)return [0,0,0];
  if(memo.has(S))return memo.get(S);
  states++;const n=pop(S);let best=1e9,w=1e9,form=0;
  for(const [q,M] of forms){let a=S&M,b=S^a;if(!a||!b)continue;
   const L=rec(a),R=rec(b),s=n+L[0]+R[0],c=1+Math.max(L[1],R[1]);
   if(s<best){best=s;form=q;}w=Math.min(w,c);
  }let v=[best,w,form];memo.set(S,v);return v;
 }
 return {ans:rec(all),states};
}
function path(x,n){let p=0;for(let i=1;i<n;i++)p^=(x>>(i-1)&1)&(x>>i&1);return p;}
const results=[];
for(let n=2;n<=7;n++)results.push([n,"path",solve(n,x=>path(x,n),"interval")]);
for(let n=2;n<=6;n++)for(let r=1;2*r<=n;r++)for(let a=0;a<=(2*r<n);a++){
 let parity=x=>path(x,1)^(Array.from({length:r},(_,i)=>((x>>2*i&1)&(x>>(2*i+1)&1))).reduce((x,y)=>x^y,0))^(a*(x>>2*r&1));
 const s=solve(n,parity,"all"), p=(r+1)*(1<<n)-(a?0:(1<<(n-r)));
 if(s.ans[0]!==p||s.ans[1]!==r+1)throw Error([n,r,a,s,p]);
 results.push([n,r,a,s]);
}
console.log(results);
}
{
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
let assignments=0, charts=0;
for(let m=1;m<=17;m++)for(let s=-1;s<=1;s++){
 let bias=0,n=0;
 for(let x=0;x<(1<<m);x++){
  let w=pop(x);if(s>=0&&(w&1)!==s)continue;n++;
  // Raw mod-4 lift with a fixed, nonconstant pattern of known high digits.
  const known=(m+3)%4, target=((w+2*known)>>1)&1, q=((w*(w-1)/2)&1)^(known&1);
  if(q!==target)throw Error([m,s,x]);bias+=q?-1:1;assignments++;
 }
 let r,active;
 if(s===-1){r=Math.floor(m/2);active=m%4===3;}
 else if(m%2){r=(m-1)/2;active=false;}
 else {r=m/2-1;active=!!((m/2+s)&1);}
 if(Math.abs(bias)!==(active?0:n/2**r))throw Error([m,s,bias,n,r,active]);
 charts++;
}
console.log({assignments,charts});
}
