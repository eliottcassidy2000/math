// Exact coefficient and Sturm replay for the real-quartic nearest-address theorem.
const result=(()=>{
const out=[];let real=0,irr=0;
function reduc(t,s,u,n){
 for(let k=-16;k<=16;k++)if(k&&n%k===0&&((k-t)*k+s)*k*k-u*k+n===0)return true;
 for(let b=-16;b<=16;b++)if(b&&n%b===0){const d=n/b;
   if(b===d){ if(u!==t*b)continue;const D=t*t-4*(s-2*b), r=Math.sqrt(D);if(Number.isInteger(r)&&(t+r)%2===0)return true; }
   else { const a=(t*b-u)/(d-b); if(Number.isInteger(a)&&a*(-t-a)+b+d===s)return true; }
 }
 return false;
}
const M=1000;
for(let t=-8;t<=8;t++)for(let s=-24;s<=24;s++){
 const A=3*t*t-8*s;if(A<=0)continue;
 for(let u=-32;u<=32;u++){
  const B=12*u-2*t*s;
  for(let n=-16;n<=16;n++){
   if(!n||(1-t+s-u+n)%2===0)continue;
   const C=t*u-16*n,D=-2*s*A*A+4*C*A-3*t*B*A-4*B*B,E=u*A*A-3*t*C*A-4*B*C;
   if(D<=0)continue;
   if(BigInt(A)*BigInt(E)**2n-BigInt(B)*BigInt(E)*BigInt(D)+BigInt(C)*BigInt(D)**2n>=0n)continue;
   real++;
   if(reduc(t,s,u,n))continue;irr++;
   const t0=BigInt(t*M),s0=BigInt(s*M*M),u0=BigInt(u*M**3),n0=BigInt(n*M**4);
   const v=j=>{const z=BigInt(j),f=(((z-t0)*z+s0)*z-u0)*z+n0;
    const a=[f>0n?1:f<0n?-1:0,Math.sign(((4*j-3*t*M)*j+2*s*M*M)*j-u*M**3),Math.sign((A*j+B*M)*j+C*M*M),Math.sign(D*j+E*M),1];
    let prev=0,sw=0;for(const x of a){if(x===0)continue;if(prev*x<0)sw++;prev=x;}return sw;};
   const L=-8000,R=8000,vl=v(L),vr=v(R);if(vl-vr!==4)continue;
   const roots=[];function visit(a,b,va,vb){if(va===vb)return;if(b-a===1){for(let i=va;i>vb;i--)roots.push(a);return}const m=(a+b)>>1,vm=v(m);visit(a,m,va,vm);visit(m,b,vm,vb);}
   visit(L,R,vl,vr);
   const lo=roots.reduce((p,x)=>p+(x>=0?100*x:440*(-x-1)),0);
   if(lo<=800000)out.push({t,s,u,n,roots,lo,hi:roots.reduce((p,x)=>p+(x>=0?100*(x+1):441*(-x)),0)});
  }
 }
}
return {real,irr,out};
})();
const expected=[[5,4,-2,-1],[5,5,-1,-1],[5,6,0,-1],[6,7,0,-1],[6,8,-1,-1],[6,8,1,-1],[6,9,2,-1],[6,10,3,-1],[7,12,4,-1],[7,13,3,-1],[7,13,5,-1],[7,13,7,1],[7,14,6,-1],[7,14,8,1],[7,15,9,-1],[8,14,7,1],[8,15,8,1],[8,16,9,1],[8,17,10,1],[8,18,9,1],[8,18,11,1],[8,18,12,2],[8,18,13,1],[8,19,12,1],[8,19,13,2],[8,19,14,1],[8,20,16,2],[8,20,17,3]];
if(JSON.stringify(result.out.map(o=>[o.t,o.s,o.u,o.n]))!==JSON.stringify(expected))throw Error("shortlist");
if(result.out.some(o=>o.t===8&&o.roots.some(x=>x<=0)))throw Error("nonpositive tie");
console.log(JSON.stringify(result));