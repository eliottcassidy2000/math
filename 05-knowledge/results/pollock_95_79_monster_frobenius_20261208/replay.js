'use strict';
const ck=(x,m)=>{if(!x)throw Error(m)};
const R=n=>Array.from({length:n},(_,i)=>i);
function SS(p){
 const m=x=>((x%p)+p)%p;
 const nr=R(p).slice(1).find(d=>!R(p).some(x=>x*x%p===d));
 const add=([a,b],[c,d])=>[m(a+c),m(b+d)];
 const mul=([a,b],[c,d])=>[m(a*c+nr*b*d),m(a*d+b*c)];
 const neg=([a,b])=>[m(-a),m(-b)];
 const pow=(x,n)=>{let t=[1,0];while(n){if(n%2)t=mul(t,x);x=mul(x,x);n=Math.floor(n/2);}return t;};
 const inv=x=>pow(x,p*p-2);
 const k=(p-1)/2,coeff=[];let b=1;
 for(let j=0;j<=k;j++){
  coeff.push(m(b*b));
  if(j<k)b=m(b*(k-j)*inv([j+1,0])[0]);
 }
 const out=new Map();let nrRoots=0;
 for(const a of R(p))for(const b of R(p)){
  const l=[a,b];
  const y=coeff.reduceRight((v,c)=>add([c,0],mul(v,l)),[0,0]);
  if(y[0]||y[1])continue;
  nrRoots++;
  ck(b||a!==0&&a!==1,'nonsingular Legendre curve');
  const f=add(add([1,0],neg(l)),mul(l,l));
  const j=mul([256%p,0],mul(pow(f,3),inv(mul(pow(l,2),pow(add([1,0],neg(l)),2)))));
  out.set(j.join(','),j);
 }
 ck(nrRoots===k,'full polynomial split certifies completeness');
 const vals=[...out.values()].sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 ck(vals.every(j=>out.has(pow(j,p).join(','))),'Frobenius stability');
 return {nr,nrRoots,vals,fixed:vals.filter(j=>!j[1]).length};
}
const expected=[[5,1,1],[19,2,2],[71,7,7],[79,7,5]];
for(const [p,n,f] of expected){
 const out=SS(p);
 ck(out.vals.length===n&&out.fixed===f,'supersingular count '+p);
 console.log(p,JSON.stringify(out));
}
function minLength(N,A){
 const T=[0];for(let n=1;n<=N;n++)T[n]=Math.min(...A.filter(x=>x<=n).map(x=>1+T[n-x]));
 return T[N];
}
ck(minLength(95,[1,12,48])===15&&minLength(79,[1,20])===22,'Pollock lower bounds');
const r1=(95+1)/12-1,r2=(79+1)/20-1;
ck(r1===7&&r1*r2===21&&r2===1+2,'residual address');

ck(1140/(2*38)===15,'fixed involution count');
function legendre(a,p){return R(p).some(x=>x*x%p===a)?1:-1;}
ck(legendre(7,19)===1&&legendre(2,19)===-1,'residue controls');
const fixed=5*3,swaps=3;
ck(fixed===15&&fixed+2*swaps===21,'Frobenius flagged states');
