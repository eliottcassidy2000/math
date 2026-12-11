const assert=require("node:assert/strict");
const rev=(x,k)=>{let y=0;while(k--){y=2*y+(x%2);x=Math.floor(x/2);}return y;};
const v2=x=>{let e=0;while(x%2===0){x/=2;e++;}return e;};
const len=x=>x===0?0:x.toString(2).length;
function F(q){let p=0,r=q+1;while(q){const b=q%2;q=Math.floor(q/2);if(b&&!p)r++;if(!b)r+=q;p=b;}return r;}
const at=(Q,A)=>{const U=A/Q-1;return F(Q)+F(U)-U-U%2-1+2*Q*U;};
const word=(q,set,clear)=>q?q.toString(2).replace(/[01]/g,b=>b==="1"?set:clear):"";
function construct(Q,V,k,x){
 const X=Array.from({length:k},(_,i)=>(Math.floor(x/2**i)%2)?"L":"R").join("");
 const P=word(Q,"L","R"),S=word(V-1,"R","L").split("").reverse().join("");
 return [P+"R"+X+"R"+S,P.length,P.length+k+1];
}
function ham(w){
 let h=+(w[0]==="L")+(w.at(-1)==="R");
 for(let j=1;j<w.length;j++)if(w[j-1]==="R"&&w[j]==="L")h++;
 for(let j=0;j<w.length;j++)if(w[j]==="R")for(let i=0;i<j;i++)if(w[i]==="L")h+=2**(j-i-1);
 return h;
}
function inspect(w,i,j){
 const a=ham(w),x=ham(w.slice(0,i)+w[i]+w.slice(i)),y=ham(w.slice(0,j)+w[j]+w.slice(j));
 const b=ham(w.slice(0,i)+w[i]+w.slice(i,j)+w[j]+w.slice(j));
 return [a,(x-a)/2,(y-a)/2,(b-x-y+a)/4];
}
let boards=0,amb=null;
for(let k=1;k<=12;k++){
 const seen=new Map();
 for(let z=2**(k-1)+1-(k===1?1:0);z<2**k;z+=2){
  const w=rev(z,k);if(w<z)continue;
  const product=z*w;
  if(seen.has(product)&&amb===null)amb=[k,seen.get(product),z,product];
  seen.set(product,z);
 }
}
assert.deepEqual(amb,[12,2375,2755,8609375]);
for(let k=0;k<=7;k++)for(let x=0;x<2**k;x++)for(let Q=1;Q<=7;Q++)for(let V=1;V<=7;V++){
 const y=rev(x,k),J=2**k*Q*V,E=Q*x,G=V*y,A=2*J-E,B=2*J+G;
 const [w,i,j]=construct(Q,V,k,x);
 assert.deepEqual(inspect(w,i,j),[at(Q,A),A,B,J]);boards++;
 if(!x)continue;
 const l=v2(J)-v2(E)-v2(G),r=v2(x),s=v2(y),z=x/2**r,zr=y/2**s;
 assert.equal(zr,rev(z,l));assert.equal(2**l*E*G/J,z*zr);
 assert.equal(w.length+1,len(E/z)+len(G/zr-1)+l+3);
}
for(const [z,Q,V,H] of [[2375,29,25,11919803],[2755,25,29,11919809]]){
 const [w,i,j]=construct(Q,V,12,z);
 assert.deepEqual(inspect(w,i,j),[H,5870325,6029825,2969600]);
 assert.equal(w.length+1,25);
}
console.log({boards,amb});
