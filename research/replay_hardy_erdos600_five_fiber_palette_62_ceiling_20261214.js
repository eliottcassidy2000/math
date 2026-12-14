const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function cert(A,B,C,target){
 const full=(1<<(B*C))-1,holes=Math.floor((A*B+A*C+B*C-target-1)/3);
 function tryCore(F){
  const e=pop(F),rs=(1<<C)-1,opts=[];
  for(let rb=1;rb<1<<B;rb++)for(let rc=1;rc<1<<C;rc++){
   let S=0,seen=0,doub=0,ok=true;
   for(let j=0;j<B;j++)if(rb&(1<<j)){
    const z=(F>>(j*C))&rc,k=pop(z);if(!k||k>2||(doub&z)){ok=false;break;}
    S|=z<<(j*C);doub|=seen&z;seen|=z;
   }
   if(ok&&seen===rc)opts.push([S,pop(rb)+pop(rc),pop(S)]);
  }
  opts.push([0,0,0]);opts.sort((x,y)=>y[1]-x[1]);
  if(e+A*opts[0][1]<=target)return false;
  const reach=new Uint32Array(opts.length+1),max=new Uint8Array(opts.length+1);
  for(let i=opts.length-1;i>=0;i--){reach[i]=reach[i+1]|opts[i][0];max[i]=Math.max(max[i+1],opts[i][2]);}
  function go(k,i,X,Y,s){
   if(!k)return X===F&&s+e>target;
   if((X|reach[i])!==F||pop(F&~X)>k*max[i])return false;
   for(let j=i;j<opts.length;j++){
    const [U,c]=opts[j];if(e+s+k*c<=target)break;
    if(!(U&Y)&&go(k-1,j,X|U,Y|(U&X),s+c))return true;
   }return false;
  }
  return go(A,0,0,0,0);
 }
 function rec(j,h,F){
  if(tryCore(F))return true;if(!h)return false;
  for(let i=j;i<B*C;i++)if(rec(i+1,h-1,F^(1<<i)))return true;
  return false;
 }
 return {witness:rec(0,holes,full)};
}

for(const [a,b,c,y] of [[3,5,5,39],[4,4,5,41],[4,5,5,47],[3,3,5,28],[3,4,5,34]]){
 for(const s of new Set([[a,b,c],[b,a,c],[c,a,b]].map(x=>x.join(',')))){
  const z=s.split(',').map(Number);
  if(cert(...z,y).witness)throw Error('local '+s);
 }
}
function small(a,b,c){
 if(a===0)return 0;
 if(a===1){let best=0;for(let r=1;r<=b;r++)for(let s=1;s<=c;s++)if(Math.max(r,s)<=2*Math.min(r,s))best=Math.max(best,r+s+Math.min(r*s,2*r,2*s));return best;}
 if(a===2)return Math.min(2*c+4*b,c+6*b,10*b);
 return ({333:21,334:25,344:30,444:36,335:28,345:34,355:39,445:41,455:47,555:51})[100*a+10*b+c];
}
for(let a=0;a<=5;a++)for(let b=a;b<=5;b++)for(let c=b;c<=5;c++){
 const [x,y,z]=[a-2,b-2,c-2],P=12+2*(x+y+z)+x*y+x*z+y*z;
 const A=[a,b,c].filter(x=>x===0).length,B=[a,b,c].filter(x=>x===1).length,F=[a,b,c].filter(x=>x===5).length;
 const J=+(A===2&&F===1),J2=+(a===0&&b<=1&&c===5);
 const U=P+ +(a===2&&b===3&&c===3)-Math.max(2*A+B+F-3*J,5*A+B+F-3*A*(A-1)-3*J2);
 if(!(small(a,b,c)<=U))throw Error([a,b,c,small(a,b,c),U]);
}
let cnt=0,max=0;
for(let a=0;a<=27;a++)for(let b=0;b+a<=27;b++)for(let d=0;d+b+a<=27;d++)for(let f=0;f+d+b+a<=27;f++){
 const z=8+b+2*a-2*d-3*f,v=27-z-a-b-d-f;if(z<0||v<0)continue;cnt++;
 const ez=Math.min(a*(a-1)/2,Math.floor(a*(a+3)/6)),j=Math.min(ez,5*f);
 const pen=Math.max(10*a+5*b+5*f-3*j,25*a+5*b-10*f-6*ez);
 max=Math.max(max,634+d+3*a+b+3*f-pen+Math.min(45,5*v,Math.floor(z*(z+3)/6)));
}
if(cnt!==3896||max!==648)throw Error([cnt,max]);
console.log({cnt,max});
