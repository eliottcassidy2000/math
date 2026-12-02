'use strict';
const ok = (v,msg) => { if (!v) throw Error(msg); };
let cases=0;
for(let x=-16;x<=8;x++) for(let y=-80;y<=80;y++) {
  // x,y here stand for x/16,y/16. a=17/16, b=9/16, t=1/16.
  // Compute the filter multiplier directly:
  // lambda = 7/8 + (9/8)/(16*(a-rho))
  //        = 7/8 + (9/8)/(9-x-i*y).
  const denom=64*((9-x)**2+y*y);
  const num=(72-7*x)**2+49*y*y;
  ok(Math.sign(num-denom)===Math.sign(144*x-15*(x*x+y*y)),'disk test');
  cases++;
}
const abs=x=>x<0n?-x:x;
function gcd(x,y) { x=abs(x); y=abs(y); while(y) [x,y]=[y,x%y]; return x; }
function G(a,b=0n,d=1n) {const g=gcd(gcd(a,b),d)*(d<0n?-1n:1n);return [a/g,b/g,d/g];}
const add=([a,b,d],[c,e,f])=>G(a*f+c*d,b*f+e*d,d*f);
const neg=([a,b,d])=>[-a,-b,d];
const mul=([a,b,d],[c,e,f])=>G(a*c-b*e,a*e+b*c,d*f);
const conj=([a,b,d])=>[a,-b,d];
const reflected=([a,b,d])=>G(a*d,b*d,a*a+b*b);
const eq=(a,b)=>a.every((x,i)=>x===b[i]);
const zero=G(0n),one=G(1n),half=G(1n,0n,2n);
function pow(z,n){let v=one;while(n--)v=mul(v,z);return v;}
function coeff(w,m=1n){const d=add(one,neg(w));return mul(G(-m),mul(d,d));}
const off=G(1n,2n,2n);
const on=G(0n,1n);
const r=3n, modes=[off,conj(off),reflected(off),conj(reflected(off)),on,conj(on)];
const lambda=w=>mul(half,add(one,neg(w)));
ok(off[0]**2n+off[1]**2n>off[2]**2n,'off-line mode grows before filtering');
const normBelow=(w,p,q)=>q*q*(w[0]**2n+w[1]**2n)<p*p*w[2]**2n;
ok(modes.every(w=>normBelow(lambda(w),3n,4n)), 'all noncentral modes contract');
const N=24; let sum=zero,rounded=zero,binom=1n;
for(let j=0;j<=N;j++){
  let c=G(j%2?4n*r:-4n*r);
  for(const w of modes)c=add(c,mul(coeff(w),pow(w,j)));
  ok(c[1]===0n,'real coefficient');
  const [n,,s]=c;
  // Round toward zero, then perturb only at exact integer entries.
  const h=G(n%s===0n ? n/s+BigInt(j%2?1:-1) : n/s);
  const k=G((j%2?1n:-1n)*binom,0n,4n*2n**BigInt(N));
  sum=add(sum,mul(k,c)); rounded=add(rounded,mul(k,h));
  binom=binom*BigInt(N-j)/BigInt(j+1);
}
let expected=G(r);
for(const w of modes)expected=add(expected,mul(G(-1n,0n,4n),mul(coeff(w),pow(lambda(w),N))));
ok(eq(sum,expected),'exact binomial transform');
const error=add(rounded,neg(sum));
ok(4n*abs(error[0])<=error[2],'bounded rounding error');
ok(2n*abs(rounded[0]-r*rounded[2])<rounded[2],'rounding recovers the central rank');
console.log(cases+' exact disk cases; synthetic symmetric rank-3 spectrum passed.');
