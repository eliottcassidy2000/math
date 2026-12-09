(function certify(log) {
 const ck=(v,m)=>{if(!v)throw Error(m)};
 const gcd=(a,b)=>b?gcd(b,a%b):a, frac=(n,d=1n)=>{let g=gcd(n,d);return[n/g,d/g];};
 const cmp=(a,b)=>{let u=a[0]*b[1]-b[0]*a[1];return u<0n?-1:u>0n?1:0;};
 const lo=[1n,1n],hi=[9n,1n],m=[2n,3n,8n],w=[245065n,317143n,122533n];
 let pts=[lo,hi],values=[1n];
 const mul=(a,g)=>frac(a[0]*g,a[1]),div=(a,g)=>frac(a[0],a[1]*g);
 function locate(y){
   if(cmp(y,lo)<=0||cmp(y,hi)>=0)return 0n;
   let i=0,j=pts.length-1;while(j-i>1){let k=(i+j)>>1;if(cmp(pts[k],y)<0)i=k;else j=k;}
   return values[i];
 }
 let maxNum=0n,maxDen=1n;
 for(let n=1;n<=20;n++){
   let next=[lo,hi];
   for(let p of pts)for(let g of m)for(let q of [mul(p,g),div(p,g)])if(cmp(q,lo)>0&&cmp(q,hi)<0)next.push(q);
   next=next.sort(cmp).filter((p,i,a)=>i===0||cmp(p,a[i-1])!==0);
   let nv=[];
   for(let i=0;i+1<next.length;i++){
     let [a,b]=next[i],[c,d]=next[i+1],y=frac(a*d+b*c,2n*b*d);
     let cur=0n;for(let j=0;j<3;j++)cur+=w[j]*(locate(mul(y,m[j]))+locate(div(y,m[j])));
     if(n===20){let g=locate(y);ck(g>0n&&cur<=715000n*g,"Schur gate "+i);if(cur*maxDen>maxNum*g){maxNum=cur;maxDen=g;}}
     nv.push(cur);
   }
   [pts,values]=[next,nv];
 }
 log(`Upper certificate on ${values.length} intervals: ${Number(maxNum)/Number(maxDen)/1e6} < 0.715`);
 const p=[[0,0],[1,0],[0,1],[3,0],[2,0],[1,1],[-1,1],[0,2],[3,-1],[2,-1],[-1,2],[-3,2],[4,-1],[-2,2],[-3,3],[4,-2]];
 const a=[74,70,100,46,54,63,57,65,36,35,55,24,15,26,10,6];
 const s=[0,0,0];
 for(let i=0;i<p.length;i++){
   let [x,y]=p[i],z=frac(2n**BigInt(Math.max(x,0))*3n**BigInt(Math.max(y,0)),2n**BigInt(Math.max(-x,0))*3n**BigInt(Math.max(-y,0)));
   ck(cmp(z,lo)>=0&&cmp(z,hi)<=0,"packet outside aperture");
   for(let j=i+1;j<p.length;j++){let [u,v]=p[j];if(y===v&&Math.abs(x-u)===1)s[0]+=a[i]*a[j];if(x===u&&Math.abs(y-v)===1)s[1]+=a[i]*a[j];if(y===v&&Math.abs(x-u)===3)s[2]+=a[i]*a[j];}
 }
 const total=a.reduce((s,x)=>s+x*x,0),num=2*(s[0]*245064+s[1]*317142+s[2]*122532);
 ck(s.join()==="30873,25321,4964"&&total===44010&&num>736000*total,"lower packet gate");
 log(`Lower certificate: ${num/(1e6*total)} > 0.736`);
})(console.log);
