const must=x=>{if(!x)throw Error("certificate")};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const isprime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(p=>n%p!==0);
const P=Array.from({length:1000},(_,i)=>i).filter(isprime);
let m=0, u=0, tests=0;
const sq=(a,p)=>{ a=(a%p+p)%p; return Array.from({length:p-1},(_,i)=>i+1).some(x=>(x*x)%p===a);};
for(let r=1;r<380;r++)if(gcd(r,380)===1){
 u++;if(r%4===3&&(sq(r,5)||sq(-r,19)))m++;
}
must(8*m===3*u);
for(const p of P.filter(p=>p>19)){
 let n=0;for(let s=0;s<p;s++)if(((4*s*s-2*s-1)%p===0)||((4*s*s-2*s+5)%p===0))n++;
 must(n===2+(sq(5,p)?1:-1)+(sq(-19,p)?1:-1));tests++;
}
for(let s=0n;s<=5000n;s++){
 const b=2n*s*s-s+1n,y=4n*s*s+1n,z=4n*s*s-4n*s+2n;
 must(y*y+z*z===8n*b*b-3n);
 must(5n%gcd(y,z)===0n);
}
console.log({classes:u,locked:m,tests,shearIdentities:5001});
