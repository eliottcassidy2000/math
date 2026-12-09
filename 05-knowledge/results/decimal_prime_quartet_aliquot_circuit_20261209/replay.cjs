'use strict';
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const ok=(a,m)=>{if(!a)throw Error(m)};
const R=n=>Array.from({length:n},(_,i)=>i);
function gcd(a,b){return b?gcd(b,a%b):a;}
const c4=a=>a%4===1?1:-1,c5=a=>[1,4].includes(a%5)?1:-1;
for(let t=0;t<100;t++)for(const r of [1,3,7,9])eq(c4(10*t+r)*c5(10*t+r),(-1)**t);
eq(R(21).filter(t=>[1,3,7,9].every(r=>gcd(10*t+r,210)===1)),[1,10,19]);
eq(R(42).filter(t=>[1,3,7,9].every(r=>gcd(10*t+r,210)===1)),[1,10,19,22,31,40]);
function loc(n,p){let r=1;for(let d=1;d<p;d++)if(d*d%p===n%p)return r;return -r;}
function sym(n,p){return p===2?[1,7].includes(n%8)?1:-1:loc(n,p);}
function perm(a){return a.length?a.flatMap(i=>perm(a.filter(j=>j!==i)).map(x=>[i,...x])):[[]];}
for(const [j,p] of [[2,3,5,7],[11,13,17,19],[101,103,107,109]].entries()){
 const H=(z)=>perm(p).filter(P=>P.slice(1).every((b,k)=>{const a=P[k];return (z===(a<b)?sym(a,b):sym(b,a))===(a<b?1:-1);})).length;
 eq([H(true),H(false)],[[5,5],[5,3],[3,1]][j]);
}
eq([9**2+5*2**2,2*2**2+2*2*5+3*5**2,2*5**2+2*5*3+3*3**2,8**2+5*3**2],[101,103,107,109]);
eq([96**2+5*19**2,21**2+5*46**2],[103*107,103*107]);
const par=x=>x===0?0:1^par(x&(x-1));
const F=x=>Number(Boolean((x&1)||(!(x&2)&&(x&4))));
const Q=x=>Number([1,2].includes(R(4).filter(i=>x>>i&1).length));
function anf(f){const y=R(16).map(f);for(let i=0;i<4;i++)for(let x of R(16))if(x>>i&1)y[x]^=y[x^(1<<i)];return y.flatMap((a,i)=>a?[i]:[]);}
eq(anf(F),[1,4,5,6,7]);eq(anf(Q),[1,2,3,4,5,6,8,9,10,12]);
const quadFull=f=>anf(f).every(m=>R(4).filter(i=>m>>i&1).length<=2)&&R(16).filter(x=>R(16).every(y=>(f(x)^f(y)^f(x^y)^f(0))===0)).length===1;
let num=0;
for(let v=1;v<16;v++)for(let a=1;a<16;a++)for(let b=a+1;b<16;b++)if(!par(a&v)&&!par(b&v)){
 for(let c=0;c<4;c++){const g=x=>x^(((par(a&x)^(c&1))&&(par(b&x)^(c>>1)))?v:0);num++;ok(!quadFull(x=>F(g(x))),'one generalized Toffoli');}
}
eq(num,1260);
const A=x=>[1,4,6,13].reduce((r,v,i)=>r^(x>>i&1?v:0),8);
const T1=x=>x^((x&1)&&(x&4)?8:0),T2=x=>x^((x&2)&&(x&8)?1:0);
for(let x=0;x<16;x++)eq(F(T2(T1(A(x)))),Q(x));
// Rational enclosure for P = C_S with 2,3,5,7 excluded.
// On scale S, use lower/upper unnormalized sums with a conservative one-unit bound per term.
const S=10n**12n,N=512n;
const zl=k=>{let z=0n;for(let n=1n;n<=N;n++)z+=S/n**k;return z;};
const zu=k=>zl(k)+N+1n+S/((k-1n)*N**(k-1n));
let Z=0n;
for(let n=0n;n<N;n++)Z+=(n%2n?-1n:1n)*(S/(2n*n+1n)**2n);
const Gl=Z-N,Gu=Z+N+1n+S/(2n*N+1n)**2n;
const Rn=7n*4n*13n*62n*57n,Rd=10n*3n*12n*65n*56n;
ok(1000n*Rn*zl(3n)*Gl>998n*Rd*S*zu(4n),'P > .998');
ok(1000n*Rn*zu(3n)*Gu<999n*Rd*S*zl(4n),'P < .999');
console.log('Decimal wheel, prime reciprocity boards, two-gate calibration, and certified sign bounds passed.');
