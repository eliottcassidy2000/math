// node grh_short_rational_grid_budget_20261210.js
// Exact rational enclosure. Only the human-readable midpoint uses Number.
'use strict';
const S=1n<<100n, N=4096n, M=24n;
const b=[796n,1566n,1502n,1396n,1254n,1081n,884n,675n,465n,270n,111n];
const sum=a=>a.reduce((x,y)=>x+y,0n), abs=x=>x<0n?-x:x;
const mul=(x,y)=>x*y/S;
const ceil=(x,y)=>(x+y-1n)/y;
if(sum(b)!==10000n || sum(b.map((v,j)=>v*BigInt(2*j)))>=80000n
    ||sum(b.map((v,j)=>v*BigInt(4*j*j)))>=780000n) throw Error('moment bound');
// T_j(n/d) represented with denominator d^j; ten disjoint sign intervals.
function rootSign(n){
    const d=1000n; let p=1n,q=n, y=b[0]*d**10n+b[1]*q*d**9n;
    for(let j=2n;j<=10n;j++){
        [p,q]=[q,2n*n*q-d*d*p];
        y+=b[Number(j)]*q*d**(10n-j);
    }
    return y<0n?-1n:y>0n?1n:0n;
}
for(const l of [-989n,-917n,-755n,-557n,-300n,-37n,241n,493n,715n,885n])
    if(rootSign(l)*rootSign(l+1n)!==-1n)throw Error('root interval');
function product([c,s],[u,v]) {
    return [(c*u-s*v)/S,(c*v+s*u)/S];
}
function cis(x) {
    // x <= 256 and x/S is exact. Start at x/256 <= 1.
    const z=x/256n, z2=mul(z,z);
    let tc=S,ts=z,c=tc,s=ts;
    for(let j=1n;j<=12n;j++){
        tc=-mul(tc,z2)/((2n*j-1n)*(2n*j));
        ts=-mul(ts,z2)/((2n*j)*(2n*j+1n));
        c+=tc;s+=ts;
    }
    let a=[c,s];
    for(let j=0;j<8;j++)a=product(a,a);
    return a;
}
function value(x){
    if(x===0n)return 0n;
    const r=cis(x), w=product(r,r);
    let a=b[0]*S, power=[S,0n];
    for(let j=1;j<b.length;j++){power=product(power,w);a+=b[j]*power[0]}
    a/=10000n;
    const sinc=r[1]*S/x, sq=mul(sinc,sinc);
    return abs(mul(mul(x,mul(sq,sq)),a));
}
let trapezoid=0n;
function panel(lo,hi){
    const h=(hi-lo)*S/N;
    let t=value(lo*S)+value(hi*S);
    for(let k=1n;k<N;k++)t+=2n*value(lo*S+k*h);
    trapezoid+=ceil(t*h,2n*S);
}
panel(0n,1n);
for(let a=1n;a<256n;a*=2n)panel(a,2n*a);
const scale=4n*M*M;
const interpolation=ceil(S*scale*(135n+8n*158n+72n+16n),12n*N*N);
const tail=ceil(S*scale,2n*256n**2n);
const pointwise=ceil(S*scale*256n,1n<<30n);
const upper=trapezoid*scale+interpolation+tail+pointwise;
if(upper*100n>=2968n*S)throw Error('certificate failed: '+Number(upper)/Number(S));
console.log('P(x) trapezoid: '+Number(trapezoid*scale)/Number(S));
console.log('Certified upper bound < 29.68.');
