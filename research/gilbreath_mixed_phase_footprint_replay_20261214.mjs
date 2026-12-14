
let checks=0;
const deg=x=>31-Math.clz32(x);
const div=(a,b)=>{let q=0;while(a&&deg(a)>=deg(b)){let s=deg(a)-deg(b);a^=b<<s;q^=1<<s;}return [q,a]};
const dot=(p,i,f)=>{let z=0;for(let j=0;p>>j;j++)if(p>>j&1)z^=f(i+j);return z};
for(let D=1;D<=5;D++)for(let Q=1;Q<(2<<D);Q++){
 const [R,rem]=div(1|(1<<D),Q);if(rem)continue;
 const M=D+4;
 for(let w=0;w<(1<<M);w++)for(let c=0;c<(1<<D);c++){
  const x=i=>w>>i&1, C=i=>c>>(i%D)&1;
  let P=0;
  for(let i=0;i+deg(Q)<M;i++)if(dot(Q,i,x)!==C(i))P|=1<<(i%D);
  let F=0;
  for(let i=0;i<D;i++)if(P>>i&1)for(let j=0;R>>j;j++)if(R>>j&1)F|=1<<((i-j+D)%D);
  for(let i=0;i<M;i++){
   const j=i%D, y=x(j)^((Math.floor(i/D)&1)*dot(R,j,C));
   if(y!==x(i)&&!(F>>j&1))throw Error([D,Q,w,c,i]);
  }
  checks++;
 }
}
if(checks!==91008)throw Error(checks);
console.log(checks);