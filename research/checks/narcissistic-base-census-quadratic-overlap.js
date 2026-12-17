// Integer checks only. No large-digit census rerun.
const expected=[[1,[]],[5,[3]],[11,[]],[17,[3,13]],[30,[]],[59,[]],[62,[4]],[58,[17]],[88,[]],[134,[7]],[87,[]],[201,[]],[103,[]],[203,[]],[293,[138]]], literal=[[1,"all b≥2"],[5,"all b≥6"],[11,[]],[17,[[43,50]]],[30,[]],[59,[]],[62,[]],[58,[]],[88,[[15,128]]],[134,[[8,92]]],[87,[]],[201,[]],[103,[[5,28]]],[203,[[4,35]]],[293,[]]];
const counts=[[2,1,0],[3,5,2],[4,11,0],[5,17,2],[6,30,0],[7,59,4],[8,62,2],[9,58,2],[10,88,0],[11,134,2],[12,87,2],[13,201,6],[14,103,0],[15,202,2],[16,293,0]];
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
for(const [b,total,two] of counts){
 let k=0;
 for(let u=1;u<b;u++)for(let v=0;v<b;v++)k+=Number(u*b+v===u*u+v*v);
 eq(k,two);
}
for(const [n,want] of expected.concat([[202,[]]])){
 const bs=[];
 for(let b=2;b<=n;b++){
  let q=n,ds=[];while(q){ds.push(q%b);q=Math.floor(q/b);}
  if(ds.reduce((s,d)=>s+d**ds.length,0)===n)bs.push(b);
 }
 eq(bs,want);
}
for(const [n,want] of literal.concat([[202,[]]])){
 if(n<10)continue;
 const ds=String(n).split("").map(Number),s=ds.reduce((a,d)=>a+d**ds.length,0),hit=[];
 for(let b=1+Math.max(...ds);b<=s;b++){
  const val=ds.reduce((x,d)=>x*b+d,0);
  if(val===s)hit.push([b,s]);
  if(val>s)break;
 }
 eq(hit,want);
}
let checks=0;
for(let p=2;p<=127;p++){
 if(Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))continue;
 const a=Array.from({length:p},(_,x)=>x).filter(x=>(x*x+1)%p===0);
 eq(a.length,p===2?1:(p%4===1?2:0));
 let sum=0;
 for(let h=0;h<p;h++){
  const b=a.map(x=>(x+h)%p),o=a.filter(x=>b.includes(x)).length;
  eq(o,h===0?a.length:(a.length===2&&(h*h+4)%p===0?1:0));
  sum+=p-new Set([...a,...b]).size;checks++;
 }
 eq(sum,(p-a.length)**2);
}
console.log(checks+" local overlap identities and all numeral/base screens verified");
