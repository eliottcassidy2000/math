
const C=n=>n*(n-1)/2, U=[0,0,1,2,4,5,7,9,12,14];
function residual(t,u,loss=0){
 const R=[];
 for(let e=Math.ceil(t/2);e<=C(t);e++)for(let w=0;w<=Math.min(t,u);w++){
  const x=t-w,L=8*t-2*e-loss,T=Math.max(0,3*u-2*w-L);
  if(L<2*u-w)continue;
  for(let a=0;a<=Math.min(e,C(w));a++)for(let b=0;b<=Math.min(e-a,w*x);b++){
   const c=e-a-b;
   if(c>C(x)||2*a+b<w||2*c+b<x)continue;
   const S=7*w-2*a-b,X=8*x-2*c-b;
   for(let h=0;h<=Math.min(U[w],C(w)-a,Math.floor(S/2));h++)
    for(let q=0;q<=Math.min(w*x-b,S-2*h,X);q++){
    const g=Math.min(C(x)+Math.min(Math.floor(x/2),C(x)-c),Math.floor((X-q)/2));
    if(h+q+g>=T)R.push([e,w,a,b,c,h,q,g,T]);
   }
  }
 }
 return R;
}


if(JSON.stringify(residual(4,13))!=="[[2,4,2,0,0,3,0,0,3],[2,4,2,0,0,4,0,0,3]]")throw Error("four-site chart");
if(JSON.stringify(residual(6,21))!=="[[3,4,2,0,1,4,8,1,13]]")throw Error("six-site chart");
console.log({fourSite:residual(4,13),sixSite:residual(6,21)});