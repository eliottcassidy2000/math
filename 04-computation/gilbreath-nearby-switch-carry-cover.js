
function weightIntersection(ds,m){
 const v=Math.max(...ds), delta=ds.map(d=>v-d), k=ds.length;
 if(v-Math.min(...ds)>=2**m)return 0n;
 let f=new Map([[0,1n]]);
 for(let j=0;j<m;j++){
  const n=new Map;
  for(const [state,c] of f)for(const x of [0,1]){
   let h=0, z=0;
   delta.forEach((d,i)=>{const a=x+((d>>j)&1)+((state>>i)&1);z|=a&1;h|=(a>>1)<<i;});
   n.set(h,(n.get(h)||0n)+c*(z?1n:2n));
  }
  f=n;
 }
 return f.get(0)||0n;
}
function evenCover(S,m){
 const D=S.map(x=>x/2), n=S.length;let c=0n;
 for(let w=1;w<(1<<n);w++){const x=D.filter((_,i)=>w>>i&1);c+=((-2n)**BigInt(x.length-1))*weightIntersection(x,m-1);}
 return 2n*c;
}
function direct(S,m){
 const T=2**m,a=Array(2*T+Math.max(...S)+2).fill(0);for(const i of S)a[T+i]=1;
 let b=a,r=0;
 for(let t=0;t<T;t++){
  for(let i=0;i<b.length;){if(!b[i]){i++;continue}let j=i;while(j<b.length&&b[j])j++;r+=Math.ceil((j-i)/2);i=j;}
  b=b.slice(1).map((x,i)=>x^b[i]);
 }
 return BigInt(r);
}
function run(){let n=0;
for(let m=1;m<=7;m++)for(let d=2;d<=2*(2**m);d+=2){if(direct([0,d],m)!==evenCover([0,d],m))throw [m,d];n++;}
for(let m=2;m<=5;m++)for(let i=1;i<=8;i++)for(let j=i+1;j<=9;j++)for(let k=j+1;k<=10;k++){const S=[0,2*i,2*j,2*k];if(direct(S,m)!==evenCover(S,m))throw [m,S];n++;}
return n;}

const assert=require("node:assert/strict");assert.equal(run(),734);for(let m=2;m<=8;m++){assert.equal(direct([0,1],m),2n*3n**BigInt(m-1)+1n);assert.equal(direct([0,3],m),8n*3n**BigInt(m-2)+3n);} console.log("734 even-rail comparisons plus adjacent and distance-three formulas");
