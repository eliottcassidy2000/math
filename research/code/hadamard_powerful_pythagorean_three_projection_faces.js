const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a;}
function primeFactors(n){let a=[];n=Math.abs(n);for(let p=2;p*p<=n;p++)if(n%p===0){a.push(p);while(n%p===0)n/=p;}if(n>1)a.push(n);return a;}
function forms(m){let F=[[1,2],[1,-2],[1,5],[1,-3],[6,2],[-2,2]].slice(0,m);while(F.length<m)F.push([1,10+F.length]);return F;}
function evalAt(s,F){let u=2n*s+1n,v=s,A=u*u-v*v,B=2n*u*v,C=u*u+v*v,L=F.map(([a,b])=>BigInt(a)*A*A+BigInt(b)*B*B);return {A,B,C,L};}
function strip(a,ps){a=abs(a);for(let p of ps)while(a%p===0n)a/=p;return a;}
function run(n){
 let F=forms(n-1),bad=new Set([2,3,5]);
 for(let [i,[a,b]] of F.entries()){
  for(let x of [a,b,a-b])for(let p of primeFactors(x))bad.add(p);
  for(let [c,d] of F.slice(0,i))for(let p of primeFactors(a*d-b*c))bad.add(p);
 }
 let ps=[...bad].map(BigInt),seed=evalAt(2n,F),M=1n;
 for(let p of ps){let max=0;for(let x of [seed.A,seed.B,seed.C,...seed.L]){let j=0;while(x%p===0n){x/=p;j++;}max=Math.max(max,j);}M*=p**BigInt(max+1);}
 let groups=[];for(let j=0;j<3;j++){let z=new Map;for(let [i,[a,b]] of F.entries()){let k=Math.abs(j===0?b:j===1?a:a-b),l=z.get(k)||[];l.push(i);z.set(k,l)}groups.push([...z.values()].sort((a,b)=>b.length-a.length)[0]);}
 let checks=0,G=null;
 for(let j=1;j<=16;j++){
  let {A,B,C,L}=evalAt(2n+M*BigInt(j),F);
  if(A*A+B*B!==C*C||gcd(A,B)!==1n)throw Error("triple");
  let good=[A,B,C,...L].map(x=>strip(x,ps));
  for(let i=0;i<good.length;i++)for(let k=0;k<i;k++)if(gcd(good[i],good[k])!==1n)throw Error("packet conflict");
  let f=L.map(x=>x*x),P=f.reduce((a,b)=>a*b,1n),x=f.map(y=>P/y),g=x.reduce(gcd);
  if(G===null)G=g;else if(G!==g)throw Error("nonconstant primitive factor");x=x.map(z=>z/g);
  if(x.reduce(gcd)!==1n||new Set(x.map(String)).size!==x.length)throw Error("primitive distinct");
  for(let i=0;i<f.length;i++){let q=good[3+i]**2n;for(let k=0;k<x.length;k++)if(k!==i&&x[k]%q!==0n)throw Error("face");checks++;}
  for(let t=0;t<3;t++){let q=good[t]**2n,group=groups[t];for(let i of group)if((x[i]-x[group[0]])%q!==0n)throw Error("shadow");checks++;}
 }
 let m=F.length,ward=groups.reduce((z,g)=>z+Math.max(0,g.length/2-1),0),numer=4*m*(m-2)+4*ward,denom=8*(m-1);
 return {n,groups:groups.map(g=>g.length),numer,denom,checks,primitiveG:String(G),modulusDigits:String(M).length};
}
let results=[];for(let n=6;n<=14;n++)results.push(run(n));console.log(results);