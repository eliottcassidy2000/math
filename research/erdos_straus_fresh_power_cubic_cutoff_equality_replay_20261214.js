const prime=q=>{for(let i=2;i*i<=q;i++)if(q%i===0)return false;return q>1;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const limit=12000, rows=[];
let cases=0;
for(let q=3;q<=limit;q+=2)if(prime(q)){
 cases++;
 const Y=q*q-q+1;
 let divis=[],w=[];
 for(let a=1;a*a<=Y;a++)if(Y%a===0){divis.push(a);if(a*a!==Y)divis.push(Y/a);}
 for(const a of divis)for(const b of divis)if(a<=b&&(a+b)%q===0&&Y%(a*b)===0&&gcd(a,b)===1)w.push([a,b]);
 const t=Math.floor(Math.sqrt(q-1));
 const expected=t*t===q-1?[[q-t,q+t]]:[];
 if(JSON.stringify(w)!==JSON.stringify(expected))throw Error([q,w,expected]);
 if(w.length)rows.push(q);
}
console.log({cases,rows});
