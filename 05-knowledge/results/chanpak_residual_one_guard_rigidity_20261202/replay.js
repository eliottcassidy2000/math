'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const mod=(x,m)=>(x%m+m)%m;
const pow2=j=>1n<<BigInt(j);
const abs=x=>x<0n?-x:x;
function F(n){let f=0n;for(;n;n>>=1n)if(!(n&1n))f+=(n>>1n)+(n>>1n&1n);return f;}
const P=u=>37n+71n*u+23n*(F(u)+(u&1n));
function reverse(n,j){let v=0n;for(let i=0;i<j;i++,n>>=1n)v=(v<<1n)+(n&1n);return v;}
function tail(x,y,j){const b=pow2(j);return (16n*x+3n)*b-1n-reverse(y,j);}
function gains(x,y,j){
 const u=tail(x,y,j),a=9n*pow2(j),b=6n*pow2(j),p=P(u);
 return [P(u^a)-p,P(u^b)-p,P(u^a^b)-p];
}
function decode(A,B){
 const num=9n*B-2n*A-414n,x=(num+414n)/828n;
 const b=B-46n*(1n+x);
 let j=0;while(142n*pow2(j+1)<=b)j++;
 ok((b-142n*pow2(j))%46n===0n,'decoded right length');
 return [x,(b-142n*pow2(j))/46n,j];
}
function spend(R,minBits=3){
 ok(R%2n===0n,'even residual');
 for(let j=minBits;;j++){
  const B=pow2(j);
  for(const t of [1,2,4]){
   if(j<=t+1)continue;
   const V=(15n*pow2(t+1)+3n)*pow2(j-t-1),z=71n*V-R;
   if(z%23n)continue;
   for(let k=0n;k<22n;k++){
    const y=(2n*k+1n)*pow2(t);
    if(y>=B)continue;
    const C=(30n*pow2(t)+3n)*k+(k&1n)+15n*pow2(t)-6n+z/23n;
    const parity=mod(C,66n)===0n?0n:mod(C,66n)===34n?1n:-1n;
    if(parity<0n||C<0n)continue;
    const x=2n*(C-parity)/33n;
    if(x<2n)continue;
    const u=tail(x,y,j),v=tail(x+1n,y-1n,j);
    const [a,b,c]=gains(x,y,j),[aa,bb,cc]=gains(x+1n,y-1n,j);
    ok(a+b===c&&aa+bb===cc,'commuting protected directions');
    ok(P(v)-P(u)===R&&bb===b&&aa-a===-414n,'residual and exact guard responses');
    ok(u.toString(2).length===v.toString(2).length,'same width and motif locations');
    let kx=u^v,flips=0;while(kx){kx&=kx-1n;flips++;}
    ok(flips===t+2&&flips<=6,'physical arc budget');
    ok(decode(a,b).join(',')===[x,y,j].join(','),'exact rigidity inverse');
    return {u,v,H:P(u),j,t,k,x,y,flips,a,b};
   }
  }
 }
}
for(let j=1;j<=7;j++)for(let x=1n;x<25n;x++)for(let y=0n;y<pow2(j);y++){
 const [a,b,c]=gains(x,y,j),A=639n*pow2(j)+23n*(9n*(y-x)+(y&1n)-(x&1n)),B=142n*pow2(j)+46n*(1n+x+y);
 ok(a===A&&b===B&&c===a+b,'two exact gain formulae');
 ok(decode(a,b).join(',')===[x,y,j].join(','),'decode prefix and suffix');
}
for(let x=-300n;x<=300n;x+=2n)spend(x);
const show=x=>JSON.stringify(x,(_,v)=>typeof v==='bigint'?v.toString():v);
for(let R of [2n,4672n,-58n])console.log(R.toString()+': '+show(spend(R)));
console.log('Exact gains, rigidity inverse and signed residual witnesses checked.');

const cap=1000000001n;let B=2n,len=1,hits=0;
while(B*B<cap){B*=2n;len++;}
for(let b=0n;b<B;b++){
 const a=71n*B+23n*(B-1n-reverse(b,len)),Y=cap-37n-23n*F(b)-71n*b-23n*(b&1n);
 if(Y<0n)continue;const t=Y/a;
 if(a*t+23n*(F(t)+(b<B/2n?(t&1n):0n))===Y)hits++;
}
ok(hits===0,'the old cap is outside even the unrestricted rail');
