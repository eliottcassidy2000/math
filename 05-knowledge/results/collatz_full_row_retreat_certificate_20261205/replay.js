
const K=10000, minA=new Uint16Array(K+1),maxA=new Uint16Array(K+1);
let p=1n,q=1n,A=0,Mplus=0n,Mminus=0n,kplus=0,kminus=0;
for(let k=1;k<=K;k++){
 p*=3n;while(2n*q<p){q*=2n;A++;}
 maxA[k]=A;minA[k]=A+1;
 const hi=BigInt(k)*p/(3n*(2n*q-p)),lo=BigInt(k)*p/(3n*(p-q));
 if(hi>Mplus){Mplus=hi;kplus=k;}if(lo>Mminus){Mminus=lo;kminus=k;}
}
for(const eps of [1,-1]){
 const bound=eps===1?Mplus:Mminus;
 let checked=0,peak=0,maxk=0,arg=0,returns=[];
 for(let x=3;x<=Number(bound);x+=2){
  checked++;let y=x,a=0;
  for(let k=1;k<=K;k++){
   if(y>3002399751580330)throw Error("outside exact safe integers");
   y=3*y+eps;do{y/=2;a++;}while(y%2===0);
   peak=Math.max(peak,y);
   if(a>=minA[k]){if(eps===1&&y>=x)throw Error("plus late retreat "+x);if(k>maxk){maxk=k;arg=x;}break;}
   if(eps===-1&&y<x)throw Error("minus early retreat "+x);
   if(eps===-1&&y===x){returns.push([x,k]);break;}
  }
 }
 print({eps,bound:String(bound),recordAt:eps===1?kplus:kminus,checked,peak,maxk,arg,returns});
}
function print(x){process.stdout.write(JSON.stringify(x)+"\n");}
