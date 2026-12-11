const assert=require("node:assert/strict");
const seed=[[0,1,3,6,11,12,16],[0,1,5,10,11,13,16],[0,4,5,10,13,15,16],[0,3,5,6,11,15,16]];
const rev=(x,k)=>{let y=0n;while(k--){y=(y<<1n)|(x&1n);x>>=1n;}return y;};
function hist(a){const h=Array(17).fill(0);for(const i of a)for(const j of a)if(j>=i)h[j-i]++;return h;}
const freq=hist(seed[0]);
for(const a of seed){
 assert.deepEqual(hist(a),freq);
 assert.equal(new Set(a.map(x=>x%7)).size,7);
}
assert.equal(new Set(seed.map(a=>a.filter(x=>x<7).join(","))).size,4);
function H(w){let h=BigInt(+(w[0]==="L")+(w.at(-1)==="R")),p=0n;
 for(let i=0;i<w.length;i++){if(w[i]==="R")h+=p;else if(w[i-1]==="R")h++;
 p=(p<<1n)|BigInt(w[i]==="L");}return h;}
function word(x,a,b){return x.toString(2).replace(/[01]/g,v=>v==="1"?a:b);}
function compute(q,z){
 const p=word(q,"L","R"),x=[...word(z,"L","R")].reverse().join(""),s=[...word(z-1n,"R","L")].reverse().join("");
 const h=H(p+"R"+x+"R"+s),a=H(p+"RR"+x+"R"+s),b=H(p+"R"+x+"RR"+s),c=H(p+"RR"+x+"RR"+s);
 return [h,(a-h)/2n,(b-h)/2n,(c-a-b+h)/4n,p.length+x.length+s.length+3];
}
let checks=0;
for(let k=1;k<=3;k++){
 const ell=1+16*(7**k-1)/6,ws=new Set(),hs=new Set();
 let K,C;
 for(let a=0;a<4**k;a++){
   let z=1n;
   for(let j=0;j<k;j++){
      const v=seed[a>>(2*j)&3].reduce((v,e)=>v|(1n<<BigInt(e*7**j)),0n);
      z*=v;
   }
   const Z=z.toString(2),q=rev(z,ell);
   assert.equal(Z.length,ell);assert.equal([...Z].filter(x=>x==="1").length,7**k);
   assert(!ws.has(z));ws.add(z);
   const[h,A,B,J,n]=compute(q,z);
   const current=h-(3n*z-1n)/2n-((z>>1n)&1n);
   if(K===undefined){K=z*q;C=current;}
   assert.equal(K,z*q);assert.equal(C,current);
   assert.equal(J,K<<BigInt(ell));assert.equal(A,2n*J-K);assert.equal(B,2n*J+K);
   assert.equal(n,3*ell+3);assert(!hs.has(h));hs.add(h);checks++;
 }
}
console.log({checks,freq});
