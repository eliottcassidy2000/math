// Node 20+: node this.js zeros1
// zeros1: https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1
const fs = require("node:fs");
const assert = require("node:assert/strict");
const Z = fs.readFileSync(process.argv[2], "utf8").trim().split(/\r?\n/).map(s => {
  const [a,b] = s.trim().split(".");
  return (+a)*1e9 + (+b.padEnd(9,"0"));
});
const k = [11,6,5,4,3,3,3,2,2,2], G = Z.slice(0,k.length);
const H = k.reduce((a,b,i)=>a+(b-1)*G[i],0);
assert.equal(H,801761482471);
const z = [0,...Z.slice(0,494)];
assert.equal(z.at(-1),803243096204);
assert(z.every((v,i)=> Number.isSafeInteger(v) && (i===0 || z[i-1]<v)));
const cap = Math.ceil(H/1e9), lookup = new Int32Array(cap+1);
let j=0;
for(let bin=0;bin<=cap;bin++){
  while(z[j+1]<=bin*1e9)j++;
  lookup[bin]=j;
}
let checked=0,min=Infinity;const bad=[],vec=[];
function visit(i,v,l1){
  if(i===k.length){
    if(l1<2)return;
    checked++;
    const a=Math.abs(v); let j=lookup[Math.floor(a/1e9)];
    while(z[j+1]<=a)j++;
    const d=Math.min(a-z[j],z[j+1]-a);
    min=Math.min(min,d);
    if(d<=150){
      assert(z[j]>150 || a>150, "Zero-frequency ambiguity");
      bad.push([d,a,[...vec]]);
    }
    return;
  }
  const r=k[i]-1;
  for(let j=l1===0?0:-r;j<=r;j++){
    vec[i]=j; visit(i+1,v+j*G[i],l1+Math.abs(j));
  }
}
visit(0,0,0);
assert.equal(checked,24558177);
assert.equal(bad.length,7);
assert.equal(min,4);
assert(3*(k.reduce((s,x)=>s+x-1,0)+1)<150);
const D=10n**20n,hnum=408219945n,hden=10000000000n,q49=49n;
const htruncN=2n*(15n*q49**4n+5n*q49**2n+3n), htruncD=15n*q49**5n;
assert(htruncN*hden>hnum*htruncD);
assert(25n*1000000n**2n<24n*1020621n**2n); // z<1.020621
assert(H<802e9 && G.at(-1)<50e9 && 1/24*50/2 < Math.PI/2); // h<1/24
let low=0n;
for(let i=0;i<k.length;i++){
  const K=BigInt(k[i]), lo=BigInt(Math.floor(G[i]/1e6)), hi=lo+1n;
  assert(G[i]%1e6>3 && G[i]%1e6<1e6-3);
  const X=lo*hnum,Y=2000n*hden;
  // Lower bound 4(x-x^3/6)/(gamma_upper^2+9/4); x is a lower bound for gamma*h/2.
  // First sine-tap Fourier coefficient cos(pi/(K+1)), bounded below.
  const U=22n,V=7n*(K+1n);
  const cN=720n*V**6n-360n*U**2n*V**4n+30n*U**4n*V**2n-U**6n;
  const cD=720n*V**6n;
  low+=D*4n*cN*(6n*X*Y*Y-X**3n)*1000000n/(cD*6n*Y**3n*(hi*hi+2250000n));
}
let upper=0n;
for(const [_,f,ks] of bad){
  const floor=Math.floor(f/1e9);
  assert(f-floor*1e9>150);
  let p=405n,q=100n*BigInt(floor)**2n;
  for(let i=0;i<k.length;i++){
    const a=2*(k[i]-Math.abs(ks[i])), b=k[i]+1;
    if(a<b){p*=BigInt(a);q*=BigInt(b);}
  }
  upper+=(D*p+q-1n)/q;
}
assert(low>D*199869n/10000000n);
assert(upper<D*14018n/100000000n);
assert(D*13748n/1000000n-low+upper < -D*6098n/1000000n);
console.log({H,checked,min,bad,lowerNumerator:String(low),upperNumerator:String(upper),denominator:String(D)});
