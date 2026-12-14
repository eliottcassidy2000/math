function fold(a){for(let n=a.length;n>1;n--)for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i+1]-a[i]);return a[0];}
function drivers(a){const b=[];while(a.length){b.push(a.at(-1));a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return b;}
function invert(y,b,B){
 let s=new Set([y]);for(let j=b.length-1;j>=0;j--){
 const t=new Set();for(const x of s){t.add(b[j]+x);if(b[j]>=x)t.add(b[j]-x);}s=t;
 }
 return [...s].filter(x=>x>0&&x<=B).sort((a,b)=>a-b);
}
let checks=0;
for(let d=1;d<=6;d++)for(let w=0;w<Math.min(4**d,256);w++){
 const a=Array.from({length:d},(_,i)=>1+(w>>(2*i)&3)), b=drivers(a);
 for(let y=0;y<=12;y++){
  const got=invert(y,b,12), want=[];
  for(let x=1;x<=12;x++){
   const t=fold([...a,x]);if(t===y)want.push(x);
   if(fold([...a,x].map(v=>v+11))!==t)throw Error('translation');
  }
  if(got.length>2**d || got.join()!==want.join())throw Error([d,a,y,got,want]);
  checks++;
 }
}
console.log(checks);
