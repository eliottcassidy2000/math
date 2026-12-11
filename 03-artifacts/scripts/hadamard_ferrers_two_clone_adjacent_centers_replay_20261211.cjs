const assert=require("node:assert/strict");
function bits(x){return x?x.toString(2):"";}
function w(x,a,b){return bits(x).replace(/[01]/g,v=>v==="1"?a:b);}
function build(Q,V,z){
 const p=w(Q,"L","R"),x=w(z,"L","R").split("").reverse().join(""),s=w(V-1n,"R","L").split("").reverse().join("");
 return [p+"R"+x+"R"+s,p.length,p.length+x.length+1];
}
function H(w){
 let h=BigInt(+(w[0]==="L")+(w.at(-1)==="R"));
 for(let j=1;j<w.length;j++)if(w[j-1]==="R"&&w[j]==="L")h++;
 for(let j=0;j<w.length;j++)if(w[j]==="R")for(let i=0;i<j;i++)if(w[i]==="L")h+=1n<<BigInt(j-i-1);
 return h;
}
function reads(Q,V,z){
 const [w,i,j]=build(Q,V,z),r=H(w),a=H(w.slice(0,i)+"R"+w.slice(i)),b=H(w.slice(0,j)+"R"+w.slice(j));
 const c=H(w.slice(0,i)+"R"+w.slice(i,j)+"R"+w.slice(j));
 return [r,(a-r)/2n,(b-r)/2n,(c-a-b+r)/4n];
}
let checked=0;
for(let mask=1;mask<1<<13;mask++){
 const pos=Array.from({length:13},(_,j)=>j).filter(j=>mask>>j&1);
 if(pos.some((j,i)=>i>0&&j-pos[i-1]<5))continue;
 const L=BigInt(mask),D=1n-8n*BigInt(pos.length)-143n*pos.reduce((d,j,i)=>d+pos.slice(0,i).reduce((s,k)=>s+(1n<<BigInt(j-k-4)),0n),0n);
 for(let b=0;b<9;b++){
   const T=1n<<BigInt(b),A=4576n*L*T-143n*L,B=4576n*L*T+143n*T,J=2288n*L*T;
   const h=2n*A+286n*T+D;
   assert.deepEqual(reads(13n*L,11n*T,11n),[h,A,B,J]);
   assert.deepEqual(reads(11n*L,13n*T,13n),[h+2n,A,B,J]);checked++;
 }
}
console.log({checked});
