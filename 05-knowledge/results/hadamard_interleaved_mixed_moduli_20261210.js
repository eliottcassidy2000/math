
const apply=([a,b,c,d],[x,y],q)=>[(a*x+b*y)%q,(c*x+d*y)%q];
const C=[5,10,64,64],F=[11,22,200,200],gcd=(a,b)=>b?gcd(b,a%b):a;
let cases=0;
for(let a=3;a<=6;a++)for(const m of [3,5,9,11,15,21,35]){
 const b=2**a,q=b*m,V=[9,80],X=[1,2,2*b,2*b],Y=[1,2,4*b,4*b],R=new Map;
 for(const seed of [V,apply(F,V,q)]){
  let x=seed;for(let j=0;j<Math.ceil(a/6);j++)x=apply(C,x,q);
  for(let s=0;s<b/4;s++,x=apply(C,x,q))R.set(x[0]%b,x);
 }
 if(R.size!==b/2)throw ["dyadic",a,m,R.size];
 for(const [r,[D,U]] of R){if(gcd(gcd(D,U),m)!==1)throw ["nonprimitive",a,m,D,U];
  const root=(D%m)*m+(U*b)%m, reaches=new Set(),states=new Set([root]);
  for(const p of states){
    const d=Math.floor(p/m),u=p%m;
    reaches.add((d+u)%m);
    for(const A of [X,Y]){const [x,y]=apply(A,[d,u],m);states.add(x*m+y);}
  }
  if(reaches.size!==m)throw ["joint",a,m,r];cases+=m;
 }
}console.log(cases);
