
const F=n=>n===0n?0n:F(n>>1n)+((n&1n)?0n:(n>>1n)+((n>>1n)&1n));
const G=n=>F(n)-n+(n&1n);
const L=j=>1280n*j*j+68n*j-65n+29n*(F(j-1n)+F(j)+j+(j&1n));
const mod=(x,m)=>(x%m+m)%m;
function plan(b,m){
  const ell=BigInt((m-1n).toString(2).length)*(m===1n?0n:1n);
  let o=1n;
  if(m!==1n){let r=2n%m;while(r!==1n){r=2n*r%m;o++;}}
  const k=o*((2n*b+ell+o)/o),base=1n<<k,Q=base**(b-1n+ell);
  return {ell,k,base,Q};
}
function encode(t,b,m,r,q){
 const {ell,k,base,Q}=plan(b,m),D=1n<<b;
 const c=(r&3n)===1n?1n:2n;
 let delta=mod(L(c)+58n*G(t)-r,D);
 if(delta&3n)throw Error('phase parity');
 // Newton inversion, doubling bits in the inverse approximation.
 let v=1n;
 for(let i=1n;i<b;i*=2n)v=mod(v*(2n-29n*v),D);
 const w=mod(v*(delta>>2n),D>>2n);
 let u=t;
 for(let s=2n;s<b;s++)u=base*u+1n+(((w>>(s-2n))&1n)<<s);
 const pristine=base*(u*base**ell+(base**ell-1n)/(base-1n))+c;
 const z=m===1n?0n:mod((q-pristine)*((m+1n)/2n)**b,m);
 for(let i=0n;i<ell;i++)u=base*u+1n+(((z>>i)&1n)<<(b+i));
 const j=base*u+c;
 if(j/Q!==t||mod(L(j),D)!==r||mod(j,m)!==q)throw Error('encoder');
 return j;
}
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function place(N,b,m,r,q){
 const {Q}=plan(b,m);
 if(N<1000000n*Q*Q)throw Error('below threshold');
 const j0=isqrt((N+65n)/1280n)+1n;
 const j=encode((j0+Q-1n)/Q,b,m,r,q);
 const l=L(j),delta=l+2n-N;
 if(!(N<l&&delta*delta<40000n*Q*Q*N))throw Error('window');
 return [j,l];
}
for(const m of [1n,3n,11n,29n]){
 for(let b=2n;b<=7n;b++)for(let t=0n;t<4n;t++)for(let r=1n;r<1n<<b;r+=2n)
    encode(t,b,m,r,(r+t)%m);
}
for(let q of [2n,10n,5n,7n,16n,25n,4n,8n]){
 let j=encode(41n,8n,29n,255n,q);
 let l=L(j);
 let target=(q===5n||q===7n||q===4n||q===8n)?l+2n:l;
 if((q===16n||q===25n||q===4n||q===8n)?(target*target+1n)%29n:target%29n)throw Error('29 witness');
}
let b=12n,m=29n,{Q}=plan(b,m),h=1000000n*Q*Q+1n,N=h**3n;
let [j,l]=place(N,b,m,4095n,2n);
if(!(l+3n<(h+1n)**3n))throw Error('cube');
const trace=(n,b)=>{let s='';for(let i=0n;i<b;i++){let r=n&1n;s+=r;n=r?(3n*n+1n)>>1n:n>>1n;}return s;};
if(trace(l,b)!=='1'.repeat(Number(b)))throw Error('Collatz');
console.log('dyadic/address controls passed; example parent/child digits',h.toString().length,l.toString().length);

const tet=n=>n*(n+1n)*(n+2n)/6n;
function tfloor(N){let a=0n,b=1n;while(tet(b)<=N)b*=2n;while(b-a>1n){let c=(a+b)/2n;if(tet(c)<=N)a=c;else b=c;}return a;}
function pollock(N,b,r){
 const M=1n<<b, P=2n*M, a=tfloor(N-56n),u=N-55n-tet(a),d=tfloor(u),v=u-tet(d);
 let e=(mod(r-55n-tet(a)-tet(d),M)&1n)?1n:3n;
 for(let k=1n;k<b;k++)if((tet(e)^mod(r-55n-tet(a)-tet(d),M))>>k&1n)e+=1n<<(k+1n);
 let c=e+P*((tfloor(v)+P-e)/P),low=tet(a)+tet(d)+tet(c)+55n;
 if(!(a>0n&&d>0n&&c>0n&&low>N&&mod(low,M)===r))throw Error('Pollock pair');
 return [a,d,c,low];
}
if(tet(4n)+tet(5n)!==55n||tet(1n)+tet(6n)!==57n)throw Error('constant slots');
for(let b=2n;b<=9n;b++)for(let r=1n;r<1n<<b;r+=2n)pollock(281474976710657n,b,r);
const sameShell=pollock(N,b,4095n);
if(sameShell[3]+3n>=(h+1n)**3n)throw Error('Pollock shell');
console.log('55/57 Pollock lane verified, including same shell and phase at depth', b.toString());
