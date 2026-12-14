// Rectangle optimizer adapted from the cited unequal-fiber replay.
function opt(A,B,C) {
 const U=(1<<(B*C))-1,pop=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
 let best=0,w=null,canonical=0,steps=0;
 function perms(n){let out=[];function dfs(a){if(a.length===n){out.push(a);return;}for(let i=0;i<n;i++)if(!a.includes(i))dfs([...a,i]);}dfs([]);return out;}
 // Against every column permutation, lexicographically sort the rows.
 const maps=perms(C).map(p=>Array.from({length:1<<C},(_,x)=>p.reduce((s,i,j)=>s|((x>>i&1)<<j),0)));
 function canon(F){
  const RR=Array.from({length:B},(_,i)=>(F>>(i*C))&((1<<C)-1));
  if(RR.some((x,i)=>i&&x<RR[i-1]))return false;
  for(const map of maps){let x=mapRows(RR,map);if(x<F)return false;}return true;
 }
 function mapRows(R,M){return R.map(x=>M[x]).sort((a,b)=>a-b).reduce((s,x,i)=>s|(x<<(i*C)),0);}
 for(let F=U;F>=0;F--){
  const E=pop(F);if(E+A*(B+C)<=best||!canon(F))continue;canonical++;
  let options=[];
  for(let rb=1;rb<1<<B;rb++)for(let rc=1;rc<1<<C;rc++){
   let X=0,cc=Array(C).fill(0),good=true;
   for(let i=0;i<B;i++)if(rb>>i&1){
    const r=(F>>(i*C))&rc,d=pop(r);
    if(d<1||d>2){good=false;break;}
    X|=r<<(i*C);for(let j=0;j<C;j++)cc[j]+=r>>j&1;
   }
   if(good&&cc.every((d,j)=>!(rc>>j&1)||(1<=d&&d<=2)))options.push([X,pop(rb)+pop(rc),rb,rc]);
  }
  let union=0,lo=0;for(const [x] of options)union|=x;
  if(union!==F)continue;
  options.push([0,0,0,0]);options.sort((a,b)=>b[1]-a[1]);
  function dfs(i,k,S,D,e,word){
   steps++;
   if(!k){if(S===F&&E+e>best){best=E+e;w=[F,word];}return;}
   for(let j=i;j<options.length;j++){
    const [X,d,rb,rc]=options[j];if(E+e+k*d<=best)break;
    if((D&X)!==0||pop(F&~(S|X))>2*(k-1)*Math.min(B,C))continue;
    dfs(j,k-1,S|X,D|(S&X),e+d,[...word,[rb,rc]]);
   }
  }
  dfs(0,A,0,0,0,[]);
 }
 return {A,B,C,best,w,canonical,steps};
}

const v={333:21,334:25,344:30,444:36,335:28,345:34,355:39,445:41,455:47,555:51};
for(const [k,c] of [[336,30],[337,32],[338,34],[346,36],[347,38],[356,42],[446,43]]){
 const x=[...String(k)].map(Number),r=opt(x[2],x[0],x[1]);if(r.best!==c)throw Error(JSON.stringify(r));v[k]=c;
}
for(let a=2;a<=10;a++)for(let b=a;b<=10;b++)for(let c=b;c<=10;c++){
 const [x,y,z]=[a-2,b-2,c-2];if(x+y+z>8)continue;
 const U=a===2?Math.min(2*c+4*b,c+6*b,10*b):v[100*a+10*b+c];
 const P=12+2*(x+y+z)+x*y+x*z+y*z+ +(a===2&&b===3&&c===3);
 const Q=[x,y,z].reduce((s,t)=>s+(t>=3?t*(t-1)/2:0),0);
 if(!(5*(P-U)>=Q))throw Error([a,b,c,P,U,Q]);
}
console.log('all large-page bounds pass');
