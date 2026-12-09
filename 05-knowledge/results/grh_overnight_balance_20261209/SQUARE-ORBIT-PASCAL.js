"use strict";
const ck=(b,s)=>{if(!b)throw Error(s)};
function* perms(a) {
  if(!a.length)yield [];
  for(let i=0;i<a.length;i++)for(const b of perms(a.filter((_,j)=>j!==i)))yield [a[i],...b];
}
const seq=n=>Array.from({length:n},(_,j)=>j);
const fixed=g=>g.reduce((s,x,i)=>s+(x===i),0);
const square=g=>g.map(x=>g[x]);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const fr=(a,b)=>{const d=gcd(a,b);return [a/d,b/d].join("/");};
function pairOrbits(G,n) {
  const unseen=new Set(seq(n).flatMap(i=>seq(n).filter(j=>j>i).map(j=>i*n+j)));
  let u=0,rev=0,o=0;
  while(unseen.size){
    const z=unseen.values().next().value, i=Math.floor(z/n),j=z%n;
    let back=false;for(const g of G){
      const x=g[i],y=g[j];
      unseen.delete(Math.min(x,y)*n+Math.max(x,y));back||=x===j&&y===i;
    }
    u++;rev+=back;o+=back?1:2;
  }
  return {u,rev,o};
}
function act(G,n,name,expected){
  let w=0,fix=0,uo=0,ord=0;
  for(const g of G){
    const f=fixed(g);let u=0,o=0;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const direct=g[i]===i&&g[j]===j,reverse=g[i]===j&&g[j]===i;u+=direct||reverse;o+=2*direct;
    }
    ck(fixed(square(g))===f+2*u-o,name+" pointwise Adams identity");
    w+=fixed(square(g));fix+=f;uo+=u;ord+=o;
  }
  const p=pairOrbits(G,n);
  ck(fix===G.length&&uo===p.u*G.length&&ord===p.o*G.length,name+" Burnside");
  ck(w===G.length*(1+p.rev)&&w/G.length===expected,name+" square atom expected");
  console.log(name,JSON.stringify(p),"nu = "+w/G.length,"normalized endpoint "+fr(w/G.length,4*n));
}
for(let n=1;n<=7;n++)act([...perms(seq(n))],n,"S"+n,n===1?1:2);
for(let n=1;n<=12;n++)act(seq(n).map(k=>seq(n).map(x=>(x+k)%n)),n,"C"+n,1+(n%2===0));
act(seq(4).map(k=>seq(4).map(x=>x^k)),4,"V4",4);
// Quaternion character has trace 2, -2 on ±1 and zero elsewhere;
// each noncentral quaternion squares to -1.
const q8tr=[2,-2,0,0,0,0,0,0], q8sq=[0,0,1,1,1,1,1,1];
ck(q8sq.reduce((s,j)=>s+q8tr[j],0)===-8,"quaternion square atom");
for(const g of perms(seq(3))){
  const f=fixed(g),g2=fixed(square(g)),sg=f===1?-1:1;
  ck(g2-1===1+(f-1)-sg,"S3 standard square");
}
const add=([a,b],[c,d])=>[a+c,b+d], neg=([a,b])=>[-a,-b], sub=(a,b)=>add(a,neg(b));
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const pow=(a,n)=>{let b=[1n,0n];while(n--)b=mul(b,a);return b};
const eq=([a,b],[c,d])=>a===c&&b===d;
function bin(n,j){let c=1n;for(let i=1;i<=j;i++)c=c*BigInt(n-i+1)/BigInt(i);return c;}
const x=[3n,1n],y=[2n,-1n]; // two numerators of complementary reciprocal addresses over 5
for(let n=2;n<=30;n+=2){
  const atom=(a,b,j)=>mul([bin(n,j),0n],mul(pow(a,j),pow(b,n-j)));
  const mid=n/2;
  ck(eq(sub(atom(x,y,mid),atom(y,x,mid)),[0n,0n]),"complete alias on balanced ray");
  const isolated=mul(sub(x,y),atom(x,y,mid));
  ck(!eq(isolated,[0n,0n]),"mark M(t)=5t-(2-i) isolates an atom");
  for(let m=0;m<=n;m++)for(let j=0;j<=5;j++){
    const left=mul([bin(n+j,m+j),0n],mul(pow(x,j),atom(x,y,m)));
    const high=mul([bin(n+j,m+j),0n],mul(pow(x,m+j),pow(y,n-m)));
    ck(eq(left,mul([bin(n,m),0n],high)),"Bernstein coefficient transport");
  }
}
console.log("PASS: all pair-action and signed polynomial-marking controls");
