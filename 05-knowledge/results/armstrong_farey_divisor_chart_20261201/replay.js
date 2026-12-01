"use strict";
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}

const check=(ok)=>{if(!ok)throw Error("failed assertion");};
const eq=(x,y)=>check(JSON.stringify(x)===JSON.stringify(y));
function val(s,b){return [...s].reduce((a,z)=>a*BigInt(b)+BigInt(parseInt(z,36)),0n);}
function powerSum(n,b){let s=n.toString(b);return [...s].reduce((a,z)=>a+BigInt(parseInt(z,36))**BigInt(s.length),0n);}
function hist(lo,hi,b,useHighest=false) {
 let hits=[],visits=0;
 for(let k=lo;k<=hi;k++){
  const K=BigInt(k),B=BigInt(b), L=B**(K-1n),U=B**K-1n;
  const w=Array.from({length:b},(_,i)=>BigInt(i)**K),c=Array(b).fill(0);
  if(K*w[b-1]<L)continue;
  function go(d,left,S){
   if(S>U||S+BigInt(left)*w[d]<L)return;
   if(d===0){
    visits++;c[0]=left;
    const digits=S.toString(b),T=Array(b).fill(0);
    if(digits.length!==k)return;
    for(const t of digits)T[parseInt(t,36)]++;
    if(T.every((v,i)=>v===c[i]))hits.push(S.toString());
    return;
   }
   let m=0;
   if (useHighest&&d===b-1) {
    const n=L-K*w[b-2], z=w[b-1]-w[b-2];
    if(n>0n)m=Number((n+z-1n)/z);
   }
   for(let i=m;i<=left;i++){c[d]=i;go(d-1,left-i,S+BigInt(i)*w[d]);}
  }
  go(b-1,k,0n);
 }
 return {hits:hits.sort((x,y)=>x.length-y.length||x.localeCompare(y)),visits};
}
eq(hist(1,7,2).hits,["1"]);
eq(hist(1,7,3).hits,["1","2","5","8","17"]);
const dec=hist(1,12,10),top=hist(58,60,10,true);
eq(dec.hits.filter(x=>x.length===3),["153","370","371","407"]);
eq(top.hits,[]);
check(60n*9n**60n>=10n**59n&&61n*9n**61n<10n**60n);
const qh=[];
for(let k=58n;k<=60n;k++){const n=10n**(k-1n)-k*8n**k,d=9n**k-8n**k;
 const floor=(n+d-1n)/d;qh.push(Number(floor));}eq(qh,[46,51,56]);
for(let b=2;b<=300;b++){
 const n=b*b+1;let tau=0;for(let d=1;d*d<=n;d++)if(n%d===0)tau+=d*d===n?1:2;
 let cnt=0;for(let a=1;a<b;a++)for(let c=0;c<b;c++)if(a*b+c===a*a+c*c)cnt++;
 check(cnt===tau-2);
}
const chart=[];
for(let a=1;a<132;a++)for(let v=1;v<132;v++)if(a*(132-a)===v*(v-1))chart.push([a,v]);
eq(chart,[[6,28],[8,32],[26,53],[48,64],[52,65],[80,65],[84,64],[106,53],[124,32],[126,28]]);
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const rows132=[];
for(let i=0;i<=2;i++)for(let j=0;j<=1;j++)for(let k=0;k<=1;k++){
 let z=[1,0];
 for(let [x,y,e,t] of [[2,1,2,i],[4,-1,1,j],[5,-4,1,k]])
  for(let l=0;l<e;l++)z=mul(z,[x,l<t?-y:y]);
 if(z[1]<0)z=z.map(x=>-x);
 let a=(132+z[0])/2,v=(1+z[1])/2;
 check((a===0||a===132)?v===1:a*132+v===a*a+v*v);
 rows132.push([5**i*17**j*41**k,a,v]);
}
console.log({rows132});
const b=65536, r=25,s=4,u=409,v=2556,c=r*u;
check(r*u-s*v===1&&r*v+s*u===b);
for(const a of [s*u,r*v])check(a*b+c===a*a+c*c);
eq([s*u*b+c,r*v*b+c],[107227121,4187760625]);
for(const [N,A,sw,out] of [
 [153,[98,84,9,19,37,78,28],[[1,2],[2,4]],[153,151,155,133]],
 [371,[170,64,147,134,171,14,61,98],[[5,6],[0,3]],[371,367,375,367]],
 [407,[158,72,18,148,98,15,45,118],[[6,7],[3,5]],[407,403,409,413]]
]){
 const vals=[];for(let mask=0;mask<4;mask++){const B=A.slice();
 for(let i=0;i<2;i++)if(mask>>i&1){const [a,z]=sw[i];B[a]^=1<<z;B[z]^=1<<a;}vals.push(h(B));}
 eq(vals,out);
 console.log({N,rows:A,sw,vals});
}
console.log({decimalThrough12:dec, decimalEndBand:top, decimalEndBandMinNines:qh});
