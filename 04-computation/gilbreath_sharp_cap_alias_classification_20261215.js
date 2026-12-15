let words=0,pairs=0;
const abs=Math.abs, sign=Math.sign;
for(let m=2;m<=5;m++)for(let n=1;n<=6;n++){
 const seen=new Map(),u=Array(n).fill(1);
 const run=(j)=>{
 if(j<n){for(let v=1;v<=m+2;v++){u[j]=v;run(j+1)}return}
 let row=u.slice(),sig=u[0]+";"+u.map(v=>v%m).join(",")+";";
 while(row.length>1){const next=row.slice(1).map((v,i)=>v-row[i]);sig+=next.map(sign).join(",")+";";row=next.map(abs);}
 words++;
 const old=seen.get(sig);
 if(old){
  pairs++;
  let flag=0,s;
  for(let i=0;i<n;i++){
   if(u[i]===old[i]){if(s!==undefined&&s!==u[i])throw Error("varying shared gaps");s=u[i];continue;}
   const v=u[i]-old[i], f=sign(v);
   if(flag&&f!==flag)throw Error("switch direction");
   flag=f;
   const low=Math.min(u[i],old[i]);
   if(low!==(u[0]===1?2:1)||abs(v)!==m)throw Error("bad moved gap");
  }
  if(flag&&!(s===1||s===m+2))throw Error("invalid station");
 }else seen.set(sig,u.slice());
 };run(0);
}

console.log({words,pairs});
