'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const mod=(u,m)=>(u%m+m)%m;
function F(u){let f=0n;for(;u;u>>=1n)if(!(u&1n))f+=(u>>1n)+(u>>1n&1n);return f;}
const P=u=>37n+71n*u+23n*(F(u)+(u&1n));
const gcd=(a,b)=>b?gcd(b,a%b):a;
function params(M){
 let a=0,m=M;while(!(m&1n)){m>>=1n;a++;}
 let r=1,t=2n%m;
 while(r<a||t!==1n%m){r++;t=2n*t%m;}
 const R=1n<<BigInt(r);
 let delta=1n;
 if(a>0){
  const q=1n<<BigInt(a);
  while(delta%q!==2n%q)delta+=m;
 }
 const period=Number(M/gcd(M,23n*delta));
 return {a,m,r,R,period,ell:4+2*r*period};
}
function tagged(p,M,target,par=params(M)){
 const {m,r,R,period,ell}=par,g=gcd(23n,m);
 let u=(p<<4n)+2n;
 let x=0n;
 while(mod(37n+71n*(u*R+x)+23n-target,g)!==0n)x++;
 ok(x<R,'free prefix fits');
 u=u*R+x;u=u*R+R-1n;
 let f=F(u),count=0;
 const tail=(1n<<BigInt(2*r))-1n;
 // All-one placeholders leave F unchanged; every slot has the same effect on U modulo M.
 const delta=(R-1n)*u+1n;
 while(mod(60n+71n*u+23n*(f+BigInt(count)*delta)-target,M)!==0n)count++;
 ok(count<period,'rotor digit budget');
 for(let i=0;i<period-1;i++)u=u*R*R+(i<count?R-1n:tail);
 ok(u.toString(2).length===p.toString(2).length+ell&&P(u)%M===mod(target,M),'fixed-width correction');
 return u;
}
function fromBelow(X,M,target){
 const par=params(M),{r,ell}=par,E=1n<<BigInt(ell);
 let R=r;
 while(1n<<BigInt(2*(ell+R))<X)R+=r;
 const B=1n<<BigInt(ell+R),T=71n*B+23n*E,p=(X-60n)/T-1n;
 if(p<1n)return null;
 const u=(tagged(p,M,target,par)<<BigInt(R))+(1n<<BigInt(R))-1n;
 const H=P(u),q=ell-4+R;
 ok(H<=X&&mod(H,M)===mod(target,M),'below cap and requested residue');
 ok(X-H<2n*T+23n*E*p,'explicit remaining slack');
 const a=u^((1n<<BigInt(q+3))|(1n<<BigInt(q))),b=u^((1n<<BigInt(q+2))|(1n<<BigInt(q+1)));
 const ab=u^a^b;
 ok(P(a)!==H&&P(b)!==H&&P(ab)+H===P(a)+P(b),'protected internal motif');
 return {H,slack:X-H};
}
// Small fixed-width tags and a few much larger capped examples.
for(let M=1n;M<=31n;M++)for(let h=0n;h<M;h++)if((M&1n)||(h&1n))tagged(123n,M,h);
for(const M of [2n,8n,12n,23n,46n,97n]){
 const X=1n<<BigInt(2*params(M).ell+60);
 for(let d=1n;d<=3n;d+=2n)ok(fromBelow(X,M,d)!==null,'capped certificate exists');
}
const demo=fromBelow(1000000001n,2n,1n);
ok(demo!==null,'demo');
console.log('Fixed-width residues, caps and two protected gains verified; example '+demo.H+' with slack '+demo.slack);

const E=14057855n,cap=1000000001n;
ok(P(E)===999995329n&&cap-P(E)===4672n&&E.toString(2).includes('0010'),'compact bank example');
function fast2(p,a,target){
 let u=(p<<4n)+2n;
 const ones=a=>(1n<<BigInt(a))-1n,M=1n<<BigInt(a);
 u=(u<<BigInt(a))+ones(a);
 const baseline=Array.from({length:a-1},(_,i)=>i+1).reduce((v,s)=>(v<<BigInt(s+a+1))+ones(a+1),u);
 const delta=mod((target-P(baseline))*inverse23(M),M);
 ok(!(delta&1n),'even correction residual');
 const mask=mod(-delta,M);
 for(let s=1;s<a;s++)u=(u<<BigInt(s+a+1))+ones((mask>>BigInt(s)&1n)?a:a+1);
 ok(P(u)%M===target&&u.toString(2).length===baseline.toString(2).length,'quadratic width for two-power moduli');
}
function inverse23(m){let u=1n;while(23n*u%m!==1n)u++;return u;}
for(let a=1;a<=10;a++)for(let r=1n;r<(1n<<BigInt(a));r+=2n)fast2(81n,a,r);
