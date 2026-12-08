// Outward-rounded fixed-point interval arithmetic on a 10^18 lattice.
const S=10n**18n, I=(l,h=l)=>[l,h], N=n=>I(BigInt(n)*S);
const dec=s=>{let [a,b='']=String(s).split('.');return I(BigInt(a)*S+BigInt((b+'0'.repeat(18)).slice(0,18)));};
const fl=(a,b)=>a/b-(a<0n&&a%b!==0n?1n:0n), ce=(a,b)=>-fl(-a,b);
const plus=(x,y)=>I(x[0]+y[0],x[1]+y[1]), neg=x=>I(-x[1],-x[0]), minus=(x,y)=>plus(x,neg(y));
function mul(x,y){const p=x.flatMap(a=>y.map(b=>a*b));return I(fl(p.reduce((a,b)=>a<b?a:b),S),ce(p.reduce((a,b)=>a>b?a:b),S));}
const div=(x,y)=>{if(y[0]<=0n)throw Error('denominator');return mul(x,I(fl(S*S,y[1]),ce(S*S,y[0])));};
function root(n){if(n<0n)throw Error('radicand');let a=0n,b=S;while(b*b<=n)b*=2n;while(b-a>1n){const m=(a+b)/2n;if(m*m<=n)a=m;else b=m;}return a;}
const sqrt=x=>I(root(S*x[0]),root(S*x[1])+1n);
function log(x){const z=div(minus(x,N(1)),plus(x,N(1))), z2=mul(z,z);let t=z,v=N(0);for(let j=0;j<25;j++){v=plus(v,div(t,N(2*j+1)));t=mul(t,z2);}let sum=mul(N(2),v);
 if(z[1]*100n>34n*S)throw Error('outside Taylor range');
 // remainder <= 2*(.34)^51/[51*(1-.34^2)] < 10^-17.
 return I(sum[0],sum[1]+10n);
}
const pi=I(3141592653589793238n,3141592653589793239n);
function cos(x){
 const turns=Math.round(Number(x[0])/(Number(S)*2*Math.PI));
 x=minus(x,mul(N(2*turns),pi));
 if(x[0]<-3200000000000000000n||x[1]>3200000000000000000n)throw Error('cos range');
 const x2=mul(x,x);let t=N(1),v=t;
 for(let j=1;j<=15;j++){t=neg(div(mul(t,x2),N((2*j)*(2*j-1))));v=plus(v,t);}
 // Taylor through order 31: remainder <= 3.2^32/32! < 10^-17.
 return I(v[0]-10n,v[1]+10n);
}


function pRoot(n,k){if(n<0n)throw Error('root');k=BigInt(k);let a=0n,b=S;while(b**k<=n)b*=2n;while(b-a>1n){const m=(a+b)/2n;if(m**k<=n)a=m;else b=m;}return a;}
const nth=(x,k)=>I(pRoot(x[0]*S**BigInt(k-1),k),pRoot(x[1]*S**BigInt(k-1),k)+1n);
const log2=log(N(2));
function bigLog(x){let k=0;while(x[0]>2n*S){x=div(x,N(2));k++;}return plus(log(x),mul(N(k),log2));}
const r=dec('1.25'), a=dec('0.45'), b=dec('0.8');
function error(X){
 const Y=mul(r,X), L=bigLog(Y), L2=mul(L,L);
 let err=plus(dec('0.5'),div(N(9),X));
 for(const k of [2,3,4]){
  const bracket=plus(a,mul(b,minus(mul(r,nth(r,2*k)),N(1))));
  const powerErr=div(mul(mul(mul(L2,nth(X,2*k)),bracket),N(k)),
    mul(mul(N(8*k*k),pi),dec((k+.5).toFixed(1))));
  err=plus(plus(err,powerErr),div(N(2250n*599n**BigInt(k)),X));
 }
 let tail=div(mul(L,nth(Y,9)),log2);
 for(const k of [5,6,7,8])tail=plus(tail,nth(Y,k));
 return div(plus(err,mul(dec('0.275'),tail)),sqrt(X));
}
for(const [exponent,target] of [[13,'0.002421'],[21,'0.000057']]){
 let E=N(0);
 for(const c of [1,4,5,20])E=plus(E,error(N(BigInt(c)*10n**BigInt(exponent))));
 E=div(E,N(4));
 if(E[1]>=dec(target)[0])throw Error('bound too weak');
 console.log('Certified error upper at 10^'+exponent,Number(E[1])/Number(S));
}
let prod=1n;
for(let p=2;p<599;p++){
 let yes=true;for(let j=2;j*j<=p;j++)if(p%j===0){yes=false;break;}
 if(yes){const n=BigInt(p);prod*=n;if(prod*10n**n>=27n**n)throw Error('theta small check');}
}
function cycle(n,k){const arr=[],seen=new Map();
 while(!seen.has(n)){seen.set(n,arr.length);arr.push(n);n=[...String(n)].reduce((a,d)=>a+Number(d)**k,0);}
 const L=arr.slice(seen.get(n)),j=L.indexOf(Math.min(...L));return L.slice(j).concat(L.slice(0,j));
}
for(const [k,m] of [[2,243],[3,2188]]){
 const map=new Map();for(let n=1;n<=m;n++){const cyc=cycle(n,k);map.set(cyc[0],cyc);}
 const sizes=[...map.values()].map(x=>x.length).sort((a,b)=>a-b);
 if(String(sizes)!==(k===2?'1,8':'1,1,1,1,1,2,2,3,3'))throw Error('wrong cycles');
 console.log('Digit power, cycle lengths',k,sizes);
}

const fac=n=>n<=1?1:n*fac(n-1);
const choose=(n,k)=>fac(n)/(fac(k)*fac(n-k));
const ways=[1,2,3,4].map(k=>Array.from({length:k+1},(_,j)=>(-1)**(k-j)*choose(k,j)*((j+1)*j/2)*j*j).reduce((a,b)=>a+b,0));
if(String(ways)!=='1,10,21,12'||ways.reduce((a,b,i)=>a+(-1)**i*b/(i+1),0)!==0)throw Error('log sieve counter');
console.log('Ordered factors for p²qr',ways);