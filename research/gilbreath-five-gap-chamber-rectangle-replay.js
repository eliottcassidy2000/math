const gcd=(a,b)=>b?gcd(b,a%b):a;
let perms=0,checks=0;
function test(v,acc=[]){
 if(v.length){for(const x of v)test(v.filter(y=>y!==x),[...acc,x]);return;}
 let z=acc,word="";
 while(z.length>1)z=z.slice(1).map((x,i)=>{const u=x-z[i];word+=u>0?"+":u<0?"-":"0";return Math.abs(u);});
 const [a,b,c,d,e]=acc;
 const yes=a>b&&d>b&&d>e&&2*d>a+e&&c>3*d-b-e;
 if((word==="-+--+---+-")!==yes||(yes&&z[0]!==2*d-a-e))throw Error(acc);
 perms++;
}
for(let a=1;a<=12;a++)for(let b=a+1;b<=13;b++)for(let c=b+1;c<=14;c++)for(let d=c+1;d<=15;d++)for(let e=d+1;e<=16;e++)test([a,b,c,d,e]);
for(let m=2;m<=38;m++)for(let d=0;d<m;d++)for(let f=0;f<m;f++){
 const A=m/gcd(m,d), B=m/gcd(m,f), want=A>1&&B>1&&!(A===B&&A<=3);
 let found=false;
 for(let x=0;x<A&&!found;x++)for(let y=0;y<B;y++){
  const u=x*d%m,v=y*f%m;
  if(new Set([0,u,v,(u+v)%m]).size===4){found=true;break;}
 }
 if(want!==found)throw Error([m,d,f,want]);checks++;
}
console.log({perms,checks});