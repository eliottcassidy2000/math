// node replay.mjs: exact integer/rational arithmetic for the counting ledger.
const ck=(x,s)=>{if(!x)throw Error(s);};
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
const rat=(a,b)=>{const g=gcd(a,b);return [a/g,b/g];};
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>rat(a*c,b*d);
function P(k,w){let t=w,s=[0n,1n],w2=mul(w,w);for(let i=0;i<k;i++){s=add(s,mul(t,[2n,BigInt(2*i+1)]));t=mul(t,w2);}return s;}
const bit=(x,W)=>{const q=4*W;return Math.floor(((x+W)%q+q)%q/(2*W));};
const floor2=n=>n.toString(2).length-1;
const pow2=n=>2**floor2(2*n-1);
for(const W of [1,2,4,8,16,64])for(let x=0;x<4*W;x++){
 const y=7*x+1,q=4*W, f=(s,t)=>[(s+t)%q,((s-t)%q+q)%q];
 ck(String(f(x,y))===String(f(x+2*W,y+2*W)),"same folded rails");
 ck(bit(x-W,W)!==bit(x+W,W),"one-bit flip");
}
const L=4096,K=floor2(L),base=4n**BigInt(K),comp=new Uint8Array(L+1);
for(let p=2;p*p<=L;p++)if(!comp[p])for(let j=p*p;j<=L;j+=p)comp[j]=1;
const D=new Int32Array(L+1),tab=[];let N=1,num=0n,last=0,old=0;
for(let n=3;n<=L;n++){
 if(!comp[n])N++;
 const k=floor2(n),s=1n<<BigInt(k);
 const p=add(add(mul([BigInt(k),1n],P(k,[1n,3n])),P(k,rat(BigInt(n)-s,BigInt(n)+s))),[BigInt(k+1),9n**BigInt(k)]);
 const scale=4n**BigInt(k),a=scale*p[1]/p[0];
 ck(0n<=a&&a<scale,"unit-speed baseline");
 num+=a*(base/scale);const B=Number(num/base);D[n]=N-B;
 if(n>3)ck(Math.abs(D[n]-last)<=1&&B-old>=0&&B-old<=1,"ledger step");
 last=D[n];old=B;
 const m=Math.floor(Math.sqrt(n));if(m*m===n){
   const W=pow2(m*(1+floor2(m)));
   ck(bit(D[n],W)===0&&D[n]>=-W&&D[n]<W,"square certificate in finite sample");
   if([2,8,16,32,64].includes(m))tab.push([n,N,B,D[n],W]);
 }
}
const haar=a=>{if(a.length===1)return [a[0]];
 const m=a.length>>1,x=haar(a.slice(0,m)),y=haar(a.slice(m));
 return [x[0]+y[0],x[0]-y[0],...x.slice(1),...y.slice(1)];
};
for(let n=1;n<=3;n++)for(let r=1;r<=2;r++){
 const l=2**n,q=2**r;let c=0;
 for(let s=0;s<q**l;s++){
  let t=s;const a=Array.from({length:l},()=>{const v=t%q;t=Math.floor(t/q);return v;});
  if(haar(a).every(x=>x%q===0))c++;
 }
 ck(c===2**(l-2**(n-Math.min(n,r))),"Haar hidden bit count");
}
for(let r=1;r<=8;r++){
 const u=2**r,a=Array.from({length:2*u},(_,i)=>+(i<u)),b=a.map(x=>1-x);
 ck(haar(a).every((x,i)=>(x-haar(b)[i])%u===0),"synthetic wheel counterexample");
}
console.log("n, pi(n), integer baseline, E(n), W on sample squares",tab);
console.log("doubled rails, unit-speed ledger and whole-tree memory passed");
