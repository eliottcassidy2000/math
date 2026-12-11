'use strict';
function signAverage(n,E){let s=0,N=0, p=[],seen=Array(n).fill(false);
 function go(){if(p.length===n){let a=1;for(const [i,j] of E)a*=p[j]>p[i]?1:-1;s+=a;N++;return;}
  for(let i=0;i<n;i++)if(!seen[i]){seen[i]=true;p.push(i);go();p.pop();seen[i]=false;}}
 go();return [s,N];
}
for(const [n,num,den] of [[3,0,1],[4,1,3],[5,0,1],[6,-2,15],[8,17,315]]){
 const E=Array.from({length:n},(_,i)=>[i,(i+1)%n]);
 const [s,N]=signAverage(n,E);
 if(s*den!==N*num)throw Error("cycle expectation");
}
for(let n=3;n<=7;n+=2){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!(i>=2&&j>=2))E.push([i,j]);
 if(signAverage(n,E)[0])throw Error("two isolated complementary vertices");
}
const a=26/25,r=1.5*(4/Math.PI**2+2/9),I=(1.5*Math.log(1.5)-.5)/81;
if(a*r>=1||3/4*(a-1)**2>=I||Math.log(a/1.1)/2+3/4*(.1)**2>=0)throw Error("exponential reserve");
let V=0;
for(let l=4;l<=48;l+=2){
 let z=0;for(let j=0;j<200;j++)z+=1/(2*j+1)**l;
 const amp=2*(2/Math.PI)**l*z;V+=amp**2/(2*l);
}
const erf=x=>{let s=0;for(let j=0,f=1;j<30;j++,f*=j)s+=(-1)**j*x**(2*j+1)/(f*(2*j+1));return 2*s/Math.sqrt(Math.PI);};
console.log({r,I,V,centerTV:erf(Math.sqrt(V/8))});
