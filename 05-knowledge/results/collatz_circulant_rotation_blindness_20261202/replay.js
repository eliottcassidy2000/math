'use strict';
const check=(x,m)=>{if(!x)throw Error(m);};
const mod=(a,m)=>(a%m+m)%m;
function inv(a,b){
 let m=b,x=1n,y=0n;
 while(b){const q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}
 return a===1n?mod(x,m):null;
}
function pow(a,k,p){let b=1n;while(k){if(k&1n)b=b*a%p;a=a*a%p;k>>=1n;}return b;}
function hits(k){
 const X=1n<<BigInt(k),L=X-1n,out=[];
 for(let r=2;r<k;r++){
  const D=(1n<<BigInt(r+1))-3n,I=inv(2n*L,D);
  if(I===null)continue;
  const j=mod(-I,D),n=(2n*j*L+1n)/D,m=(3n*n+1n)/2n;
  if(n<X/2n||n>(2n*X-3n)/3n)continue;
  check(n%2n===1n&&mod(n<<BigInt(r),L)===m,'exact cyclic hit');
  out.push([r,n.toString()]);
 }
 return out;
}
for(let k=3;k<19;k+=2)check(hits(k).length===0,'no smaller odd width');
check(JSON.stringify(hits(19))==='[[13,"281459"]]','composite precursor');
check(JSON.stringify(hits(21))==='[[5,"1375181"],[12,"1276883"]]','prime 43 certificates');
for(const [r,d,a,b,k0,K,v] of [[4,29,16,15,23,28,3],[5,61,40,39,21,60,2]]){
 for(let t=0;t<60;t++){
  const k=k0+t*K,X=1n<<BigInt(k),L=X-1n,N=BigInt(a)*X-BigInt(b),n=N/BigInt(d),m=(3n*n+1n)/2n;
  check(N%BigInt(d)===0n&&n>=X/2n&&m<X,'valid width');
  check(mod(n<<BigInt(r),L)===m,'family rotation');
  check(m%(1n<<BigInt(v+1))===1n<<BigInt(v),'valuation');
  if(r===4)check(n.toString(2).replaceAll('0','').length===(k+3)/2,'phase count');
 }
}
for(const [p,k,r,h,n,c] of [[43n,21,5,9n,1375181n,10n],[47n,23,4,2n,4628197n,16n]]){
 const support=n=>Array.from({length:k},(_,i)=>mod(((n>>BigInt(i))&1n?-1n:1n)*pow(h,BigInt(i),p),p));
 const u=support(n),v=support((3n*n+1n)/2n);
 check(new Set(u.map(x=>x.toString())).size===k&&u.every(x=>!u.includes(p-x)),'skew chart');
 check(pow(h,BigInt(r),p)===c&&u.every(x=>v.includes(c*x%p)),'origin-fixing multiplier');
}
const A=[20,1,2,7,14],B=[14,12,8,16,7],arc=(x,i,j)=>x[i]>>j&1;
function* perms(w){
 if(!w.length){yield [];return;}
 for(let i=0;i<w.length;i++)for(const p of perms(w.filter((_,j)=>i!==j)))yield [w[i],...p];
}
const P=[...perms([0,1,2,3,4])];
for(const C of [A,B]){
 check(P.filter(w=>w.slice(1).every((j,i)=>arc(C,w[i],j))).length===9,'nine Hamiltonian paths');
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)check(arc(C,i,j)+arc(C,j,i)===1,'literal tournament');
}
check(!P.some(w=>w.every((_,i)=>w.every((_,j)=>arc(A,i,j)===arc(B,w[i],w[j])))),'nine cores not isomorphic');
console.log('Checked the 43-vertex minimum, both prime families, origin-fixing multipliers, phase counts, and two nine-path cores.');
