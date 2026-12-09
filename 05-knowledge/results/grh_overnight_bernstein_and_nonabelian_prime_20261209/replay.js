"use strict";
const ok=(b,s)=>{if(!b)throw Error(s)};
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const gp=(a,n)=>{let z=[1n,0n];for(let i=0;i<n;i++)z=mul(z,a);return z;};
const [N]=mul(gp([64n,8n],9),[1n,-8n]);
const fractionalDen=65n**10n,U=2n*N; // with central atoms removed by the k=1 factor
// Two central zeros + a conjugate pair; m0 = 2 + 128/65.
const m0num=258n, m0den=65n;
ok(U*9n**9n*m0den>fractionalDen*m0num*8n**8n,"off-line slope certificate");
const perm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const sqS3=perm.filter(p=>p.every((x,i)=>p[x]===i)).length;
const sqQ8=[0,0,4,4,4,4,4,4].filter(x=>x===0).length; // 1,-1 square to 1, other six to -1
ok(sqS3-2===2&&sqQ8-4===-2,"Frobenius-Schur signs");
function pow(a,n,p){let z=1n;while(n){if(n%2n)z=z*a%p;a=a*a%p;n/=2n;}return z;}
const split=[],irreducible=[];
for(let p=5;p<=199;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(k=>p%k===0))continue;
 const P=BigInt(p);
 const roots=Array.from({length:p},(_,i)=>i).filter(i=>(i**3-2)%p===0).length;
 const w=p%3===2?0:pow(2n,(P-1n)/3n,P)===1n?2:-1;
 ok(roots-1===w,"cubic label");
 if(w===2)split.push(p);if(w===-1)irreducible.push(p);
}
console.log({weightS3:sqS3-2,weightQ8:sqQ8-4,firstSplit:split.slice(0,8),firstIrreducible:irreducible.slice(0,8),bernsteinWitness:[String(U),String(fractionalDen)]});
