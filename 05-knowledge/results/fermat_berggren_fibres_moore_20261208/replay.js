'use strict';
const assert=(b,msg)=>{if(!b)throw Error(msg);};
const A=([m,n])=>[2*m-n,m],B=([m,n])=>[2*m+n,m],C=([m,n])=>[m+2*n,n];
let xy=[2,1];for(const [f,k] of [[A,90],[B,2],[C,1],[A,22],[C,1]])for(let i=0;i<k;i++)xy=f(xy);
assert(xy.join()==='62264,20449' && xy[0]**2+xy[1]**2===2**32+1,'short Fermat address');
assert(641*6700417===2**32+1,'Fermat split');
const H=q=>q[0]**2+q[1]**2;
assert(H(A(B([2,1])))===89&&H(B(A([2,1])))===73,'noncommuting readings');
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let j=1;j<=5;j++){
 const M=2**(2**(j-1)), ps=[];
 for(let n=1;n*n<(M*M+1)/2;n++){let m=Math.floor(Math.sqrt(M*M+1-n*n));
 if(m*m+n*n===M*M+1&&gcd(m,n)===1) ps.push([m,n]);}
 assert(ps.length===(j===5?2:1),'Fermat fibers');
 assert(ps.every(([m,n])=>n===1||M<=n*n/2),'ray cutoff');
}
for(let h=1;h<=9;h++)for(let k=1;k<=20;k++){
 let x=2**h*k-1;for(let i=0;i<h;i++){assert(x%2===1,'parity itinerary');x=(3*x+1)/2;}
 assert(x===3**h*k-1,'exact landing');
}
for(let s=1;s<=6;s++)for(let h=1;h<=8;h++){
 const m=7*3**s,inv=(m+1)/2,counts=new Map();
 for(let x=0;x<m;x++){let y=x;for(let i=0;i<h;i++)y=(3*y+1)*inv%m;counts.set(y,(counts.get(y)??0)+1);}
 assert([...counts.values()].every(v=>v===3**Math.min(h,s)),'modular ternary loss');
}
let m=new Map();for(let i=0;i<27;i++){let s=i.toString(3).padStart(3,'0').split('').sort().join('');m.set(s,(m.get(s)??0)+1);}
assert([...m.values()].sort((a,b)=>a-b).join()==='1,1,1,3,3,3,3,3,3,6','simplex quotient');
console.log('All Fermat fibers, horizon bounds, marked address and ternary checks pass.');