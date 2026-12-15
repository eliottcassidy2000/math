function fold(x){while(x.length>1)x=x.slice(1).map((a,j)=>Math.abs(a-x[j]));return x[0];}
function rail(z){
 let L=0,R=0;
 while(z.length){L+=z[0];R+=z.at(-1);z=z.slice(1).map((x,i)=>x^z[i]);}return [L,R];
}
function stats(n,mask){return rail(Array.from({length:n-1},(_,i)=>(mask>>i)&1));}
function F(x,h,k){const q=Math.floor(x/h),r=x-q*h;if(k<q)return x-k*h;return (k-q)&1?h-r:r;}
let cases=0;
for(let n=2;n<=10;n++){
 const m=n-1,w=[],all=Array.from({length:m},(_,j)=>j+1);
 for(const i of all)if(+((i&m)===i)!==+((((n-i)&m)===n-i)))w.push(i);
 let r=0,pc=0;while(m>>r&1)r++;for(let b=m;b;b&=b-1)pc++;
 if(w.length!==2**(pc-r+1)-2)throw Error("support count");
 for(let mask=0;mask<2**m;mask++){
  const [L,R]=stats(n,mask),z=all.map(i=>mask>>(i-1)&1),v=w.reduce((t,i)=>t^z[i-1],0);
  if(v!==((L+R)&1))throw Error("phase");
  for(let h=1;h<=4;h++)for(let a=0;a<=2*h;a++)for(let b=0;b<=2*h;b++){
   const out=fold([a,...z.map(x=>x*h),b]);
   if(out!==Math.abs(F(a,h,L)-F(b,h,R)))throw Error("count");
   if(a<=h&&b<=h&&out!==(v?Math.abs(h-a-b):Math.abs(a-b)))throw Error("binary phase");cases++;
  }
 }
}
for(let A=1;A<=20;A++)for(let B=1;B<=20;B++){
 const N=A+B;
 const C=k=>Array.from({length:N-1},(_,j)=>j).filter(j=>(j&k)===k).length;
 const z=Array.from({length:N-1},(_,j)=>+(j+1===A));
 const [L,R]=rail(z);
 if(C(A-1)!==L||C(B-1)!==R)throw Error("single interior spike");
}
console.log({cases});
