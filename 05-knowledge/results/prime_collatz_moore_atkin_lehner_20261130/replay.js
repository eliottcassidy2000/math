'use strict';
const A=require('node:assert/strict');
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(!(p%j))return false;return true;}
function val(x){let k=0;while(!(x%2)){x/=2;k++;}return [x,k];}
function bounded(L){
 let O=[];
 for(let r=1;r<=L;r++){
  let S=new Map(), tested=0;
  for(let K=r;K<=2*r;K++){
   if(2n**BigInt(K)*5n**BigInt(r)<14n**BigInt(r)||2n**BigInt(K)*5n**BigInt(r)>16n**BigInt(r))continue;
   let a=[1];
   function f(t,left){
    if(t===r){if(left)return;let coeff=[],j=0;
     for(let i=0;i<r;i++){coeff.push(3**(r-i-1)*2**j);j+=a[i];}
     let den=2**K-3**r;
     const b=[];
     function g(j,q){
      if(j===r){tested++;
       if(q%den)return;let p=q/den;
       if(p<5||!prime(p))return;
       let v=p, P=[p];
       for(let i=0;i<r;i++){
        let [w,k]=val(3*v+b[i]);if(k!==a[i]||w<p||!prime(w)||i+1<r&&P.includes(w))return;
        if(i+1<r)P.push(w);
        v=w;}
       if(v===p)S.set(P.join(),{P,a:[...a],b:[...b],hol:b.reduce((s,x)=>s*x,1)});
       return;}
      for(let e of [-1,1]){b[j]=e;g(j+1,q+e*coeff[j]);}
     }g(0,0);return;
    }
    for(let x=1;x<=left-(r-t-1);x++){a[t]=x;f(t+1,left-x);}
   }f(1,K-1);
  }
  O.push({r,tested,cycles:[...S.values()]});
 }return O;
}
const plus=[],minus=[];for(let n=1;n<=11;n++){if(prime(4*n+1))plus.push(n);if(prime(4*n-1))minus.push(n);}
A.deepEqual(plus.slice(0,6),[1,3,4,7,9,10]);A.deepEqual(minus.slice(0,7),[1,2,3,5,6,8,11]);
for(let p=3;p<10000;p+=2)if(prime(p)){let e=p%4===1?1:-1;
 A(val(3*p+e)[0]<p);A(val(3*p-e)[0]>p);A.equal(val(3*p-e)[1],1);}
const found=bounded(11);
A.deepEqual(found.flatMap(o=>o.cycles.map(z=>z.P)),[[5,7],[5,7,11,17,13],[7,11,17,13,19],[11,17,13,19,29]]);
for(let o of found)console.log('length',o.r,'exact affine candidates',o.tested,JSON.stringify(o.cycles));
function range(n){return Array.from({length:n},(_,i)=>i);}
const P=[5,7,11,13,17,19,29];let E=P.map(p=>[-1,1].flatMap(e=>{let q=P.indexOf(val(3*p+e)[0]);return q<0?[]:[[q,e]];}));
const M=(s)=>range(7).map(i=>range(7).map(j=>BigInt(E[i].reduce((a,[q,e])=>a+(q===j?(s?e:1):0),0))));
const L=range(14).map(i=>range(14).map(j=>BigInt(E[i>>1].some(([q,e])=>2*q+((i&1)^(e<0?1:0))===j))));
function det(z){let a=z.map(r=>[...r]),p=1n,sgn=1n;
 for(let k=0;k<a.length-1;k++){
  let j=a.findIndex((r,i)=>i>=k&&r[k]);if(j<0)return 0n;
  if(j!==k){[a[k],a[j]]=[a[j],a[k]];sgn=-sgn;}
  for(let i=k+1;i<a.length;i++)for(let l=k+1;l<a.length;l++){let v=(a[k][k]*a[i][l]-a[i][k]*a[k][l]);A.equal(v%p,0n);a[i][l]=v/p;}
  p=a[k][k];for(let i=k+1;i<a.length;i++)a[i][k]=0n;
 }return sgn*a.at(-1).at(-1);}
for(let u=-7n;u<=7n;u++){
 let x=det(M(false).map((r,i)=>r.map((v,j)=>BigInt(i===j)-u*v))),y=det(M(true).map((r,i)=>r.map((v,j)=>BigInt(i===j)-u*v)));
 A.equal(x,1n-u**2n-3n*u**5n+u**7n);A.equal(y,1n-u**2n+u**5n-u**7n);
 A.equal(det(L.map((r,i)=>r.map((v,j)=>BigInt(i===j)-u*v))),x*y);
}
console.log('All determinant coefficients verified (15 evaluations at degree <=14).');
let D=[1,3,19,57],gcd=(a,b)=>b?gcd(b,a%b):a;
for(let mask=1;mask<=3;mask++){let e=D.map(d=>(mask&1&&d%3===0?-1:1)*(mask&2&&d%19===0?-1:1));
 const v=D.map(c=>D.reduce((s,d,j)=>s+e[j]*57*gcd(c,d)**2/(c*d),0));
 A.deepEqual(v,e.map(x=>x*(3+(mask&1?-1:1))*(19+(mask&2?-1:1))));
}
console.log('At level 57 the three nontrivial cusp characters have annihilators 40,72,36.');
let a=-12,b=1,S=[];
for(let k=0;k<6;k++){S.push([a,b]);[a,b]=[(a*a+33*b*b-213)/12,2*a*b/12];}
A.deepEqual([a,b],[-12,1]);A.deepEqual(S.slice(3),S.slice(0,3).map(([a,b])=>[a,-b]));A.equal(new Set(S.map(z=>z.join())).size,6);
console.log('The quadratic period-six sample gives an actual three-step sheet exchange.');
