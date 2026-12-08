'use strict';
const ck=(x,m)=>{if(!x)throw Error(m)};
const s=n=>Array.from({length:n-1},(_,i)=>i+1).filter(d=>n%d===0).reduce((a,b)=>a+b,0);
ck([20,21,29].map(s).join()==='22,11,1','aliquot labels');
const mod=(x,p)=>((x%p)+p)%p;
const U=[-7,-5,-3,-1,1,3,5,7];
const next=u=>(u*u-29)/4, r=u=>mod(22*u,29), sq=x=>x*x%29;
ck(U.every(u=>U.includes(next(u))&&r(next(u))===sq(r(u))),'eight point reduction');
ck(new Set(U.map(r)).size===8,'no collision on the rational graph');
ck(r(-7)===20&&r(-3)===21&&sq(20)===23&&sq(21)===6&&sq(6)===7&&sq(23)===7&&sq(7)===20,'leg landing');
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d);
const v29=[];for(let p=3;p<500;p+=2)if(prime(p))for(let q=p+2;q<=p+12;q+=2)if(prime(q)){
 const E=(q*q-p*p)/2,O=p*q,C=(q*q+p*p)/2;
 ck(E*E+O*O===C*C,'triangle');
 if(s(E)===E+2&&s(E)===2*s(O))v29.push([E,O,C]);
}
ck(JSON.stringify(v29)==='[[20,21,29]]','joint aliquot test');
console.log('eight rational labels and their modular reduction; 20/21 landing; unique joint aliquot triple in range');
