const wt=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const F=(x,h,k)=>{while(k--)x=Math.abs(x-h);return x};
let tapes=0,checks=0;
for(let m=1;m<=4;m++){
 const n=(1<<m)-1,L=[],R=[];
 for(let t=0;t<n;t++){
  let l=0,r=0;
  for(let j=t;;j=(j-1)&t){l|=1<<j;r|=1<<(n-1-j);if(!j)break;}
  L.push(l);R.push(r);
 }
 const feasible=new Set();
 for(let b=0;b<1<<n;b++){
  const left=L.map(u=>wt(u&b)&1),right=R.map(u=>wt(u&b)&1);
  const l=left.reduce((a,b)=>a+b,0),r=right.reduce((a,b)=>a+b,0);
  for(let u=0;u<n;u++){
   let k=0;for(let a=u;;a=(a-1)&u){k^=right[n-1-a];if(!a)break;}
   if(k!==left[n-1-u])throw Error("zeta");
  }
  const J=[];for(let j=0;j<n;j++)if(right[n-1-j])J.push(j);
  if(r===1&&l!==(1<<(m-wt(J[0])))-1)throw Error("thin one");
  if(r===2&&l!==(1<<(m-wt(J[0])))+(1<<(m-wt(J[1])))-(1<<(m-wt(J[0]|J[1])+1)))throw Error("thin two");
  feasible.add(l*(n+1)+r);tapes++;
 }
 if(m<2)continue;
 for(let h=1;h<=5;h++)for(let w=0;w<=5*h;w++)for(let v=0;v<=5*h;v++){
  const a=Math.min(w,v),b=Math.max(w,v);
  const pred=b<=h||(a>=h&&b<=2*h)||(a===2*h&&b<=3*h);
  const ok=[...feasible].every(k=>Math.abs(F(w,h,Math.floor(k/(n+1)))-F(v,h,k%(n+1)))===b-a);
  if(pred!==ok)throw Error("shield");
  checks++;
 }
}
console.log({tapes,checks});
