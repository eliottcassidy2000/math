// Width seven, strict comparison census: no merged-mod-105 histogram collision
// with both shapes prime-wheel admissible through half-span 340.
const H=340,Q=105,P=[3,5,7];
function sig(A){
 let t="",a=A.slice(1).map((v,i)=>v-A[i]);
 while(a.length>1)a=a.slice(1).map((v,i)=>{let d=v-a[i];t+=d>0?"+":d<0?"-":"0";return Math.abs(d)});
 return [t,a[0]];
}
function masks(A){return P.map(p=>A.reduce((m,x)=>m|(1<<(x%p)),0))}
function allowed(u){return !u.some((m,i)=>m===(1<<P[i])-1)}
let num=0;
for(let a=1;a<=H-6;a++)for(let b=a+1;b<=H-5;b++)for(let c=b+1;c<=H-4;c++){
 const A=[0,a,b,c],S=a+b+c,T=a*a+b*b+c*c,U=a**3+b**3+c**3;
 const s=sig(A)[0];if(s.includes("0")||!allowed(masks(A)))continue;
 for(let w=Q;w<=H-4;w+=Q)
 for(let x=a%Q||Q;x<=H-4;x+=Q)
 for(let y=b%Q||Q;y<=H-4;y+=Q){
  const z=S-w-x-y;
  if(z<=0||z>H-4||z%Q!==c%Q||z===c||w===x||w===y||w===z||x===y||x===z||y===z)continue;
  if(w*w+x*x+y*y+z*z!==T||w**3+x**3+y**3+z**3!==U)continue;
  const B=[w,x,y,z].sort((i,j)=>i-j);if(sig(B)[0]!==s)continue;
  if(Math.max(c,B[3])+4>H)continue;
  num++;
 }
}
if(num!==0)throw Error("a free-quartet candidate survives");
console.log("Checked half-spans through 340; zero candidate quartets.");
