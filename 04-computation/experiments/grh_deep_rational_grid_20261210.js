// Exact rational certificate for the 125-point GRH spectral profile.
'use strict';
const b=[148641995,297125517,296678261,295915044,294865030,293501976,291856107,289902062,287671162,285138880,282337677,279243806,275890902,272255943,268373781,264222057,259836878,255196483,250338278,245241026,239943478,234424846,228725270,222824326,216763596,210522929,204145407,197611047,190964496,184185825,177321323,170350987,163322833,156216640,149082253,141899069,134718884,127520524,120357883,113208994,106130029,99097968,92171487,85326195,78623557,72037425,65632417,59380146,53348864,47507315,41928040,36576073,31529163,26747453,22315254,18186069,14452886,11059766,8111990,5539140,3465902,1796491,692895].map(BigInt);
const roots=[995808,989720,981238,970371,957145,941592,923749,903659,881371,856940,830424,801889,771403,739041,704882,669009,631508,592472,551995,510175,467116,422920,377696,331554,284606,236966,188751,140077,91063,41829,-7507,-56823,-106001,-154920,-203461,-251506,-298938,-345642,-391505,-436414,-480260,-522937,-564341,-604371,-642930,-679923,-715262,-748859,-780634,-810508,-838409,-864270,-888027,-909623,-929005,-946126,-960944,-973423,-983533,-991249,-996553,-999432].map(BigInt);
const S=1n<<240n,N=65536n,M=128n,L=6434n*S/4096n,Q=10000000000n,scale=4n*M*M;
const abs=x=>x<0n?-x:x, divup=(a,b)=>(a+b-1n)/b, mul=(a,b)=>a*b/S;
const be=BigInt(b.length-1), sum=a=>a.reduce((x,y)=>x+y,0n);
if(b.some(v=>v<=0n)||sum(b)!==Q||sum(b.map((v,j)=>v*BigInt(2*j)))>=40n*Q
    ||sum(b.map((v,j)=>v*BigInt(4*j*j)))>=2300n*Q)throw Error('profile moments');
function signAt(x){
    const d=1000000n;
    let a=1n,c=x,s=b[0]*d**be+b[1]*c*d**(be-1n);
    for(let j=2n;j<=be;j++){
        [a,c]=[c,2n*x*c-d*d*a];
        s+=b[Number(j)]*c*d**(be-j);
    }
    return s<0n?-1:s>0n?1:0;
}
if(roots.length!==Number(be)||roots.some((x,i)=>abs(x)+2n>=1000000n||
    i&&roots[i-1]-x<=4n||signAt(x-2n)*signAt(x+2n)!==-1))throw Error('unit-circle roots');
const pi=157n*S/50n, SP4=S**4n;
function twist([c,s]){return [(c*c-s*s)/S,2n*c*s/S]}
function value(x){
    if(x===0n)return 0n;
    const z=x/4n,z2=mul(z,z);
    let c=S,s=z,tc=c,ts=s;
    for(let j=1n;j<=28n;j++){
        tc=-mul(tc,z2)/((2n*j-1n)*2n*j);
        ts=-mul(ts,z2)/(2n*j*(2n*j+1n));
        c+=tc;s+=ts;
    }
    [c,s]=twist(twist([c,s]));
    const u=twist([c,s])[0];
    let a=S,t=u,p=b[0]*S+b[1]*t;
    for(let j=2n;j<=be;j++){
        [a,t]=[t,2n*mul(u,t)-a];p+=b[Number(j)]*t;
    }
    const sx=s*S/x, sinc2=mul(sx,sx), sin2=mul(s,s);
    let alias=0n;
    for(let k=1n;k<=24n;k++)alias+=SP4/(k*pi+x)**3n+SP4/(k*pi-x)**3n;
    const signed=mul(mul(x,mul(sinc2,sinc2))+mul(mul(sin2,sin2),alias),p/Q);
    return abs(signed);
}
const step=L/N;
let t=value(L);
for(let k=1n;k<N;k++)t+=2n*value(k*step);
const trap=divup(t*step*scale,2n*S);
const interp=divup(S*scale*13n**3n*7000n,8n**3n*12n*N*N);
const err=divup(scale*L,1n<<65n);
const upper=divup((trap+interp+err)*3175n,3174n);
if(upper*100n>=2864n*S)throw Error('upper certificate failed '+Number(upper)/Number(S));
console.log('Certified J < 28.64; upper-end display '+Number(upper)/Number(S));
