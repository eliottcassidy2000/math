// node replay.js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function v(a,p){let x=0;while(a%p===0n){a/=p;x++}return x}
let tested=0, hits=0;
for(let s=1n;s<=350n;s++){
 let t=s;const factors=[[2n,v(t,2n)]];
 t/=2n**BigInt(factors[0][1]);
 for(let p=3n;p<=t;p+=2n)if(t%p===0n){let e=v(t,p);factors.push([p,e]);t/=p**BigInt(e)}
 for(let z=s+1n;z<=s+400n;z++){
  let allowed=true,g=1n;
  for(const [p,e] of factors){
   const h=v(z,p), eps=Number(p===3n);
   const ok=p===2n?(e<=3?h===e:4*h>=3*e+4):4*h>=3*(e-eps);
   if(!ok){allowed=false;break}
   const val=p===2n?(h===e?e:h>e?e-4:4*h-3*e-4):(h>=e?e:4*h-3*e+3*eps);
   g*=p**BigInt(val);
  }
  tested++;
  const N=3n*(z*z-s*s); let actual=false;
  if(N%(2n*s)===0n){
   const u=N/(2n*s);
   if(3n*u*u%(4n*s)===0n&&(u+s+z)%2n===0n){
    actual=true;hits++;
    const m=u+3n*u*u/(4n*s), a=m-u,b=m+(u+s+z)/2n,c=m+(u+s-z)/2n;
    if(a<=0n||b<=0n||c<=0n||a*b*c!==m**3n||b-c!==z||a+b+c!==3n*m+s)
      throw Error("invalid edge");
    if(gcd(gcd(a,b),c)!==g)throw Error("gcd mismatch "+s+" "+z);
    if(3n*(a*a+b*b+c*c-3n*m*m)!==12n*m*s+3n*s*s-2n*s*u)
      throw Error("norm mismatch");
   }
  }
  if(allowed!==actual)throw Error("integrality mismatch "+s+" "+z);
 }
}
console.log({tested,hits});
