// Exact finite checks of Euler-factor identities and a Frobenius bias table.
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mob=n=>{let x=n,s=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;s=-s;if(x%p===0)return 0;}return x===1?s:-s;};
for(let n=1;n<=200;n++){
 let jordan=0,psi=0;
 for(let d=1;d<=n;d++)if(n%d===0){jordan+=mob(d)*(n/d)**2;psi+=mob(d)**2*(n/d);}
 let direct=0;for(let a=1;a<=n;a++)for(let b=1;b<=n;b++)if(gcd(gcd(a,b),n)===1)direct++;
 if(direct!==jordan)throw Error('Jordan count mismatch');
 let f=n,tmp=n;for(let p=2;p<=tmp;p++)if(tmp%p===0){f=f/p*(p+1);while(tmp%p===0)tmp/=p;}
 if(f!==psi)throw Error('Dedekind psi mismatch');
}
const perms=a=>!a.length?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p]));
for(let n=2;n<=5;n++){
 const a=Array.from({length:n},(_,i)=>i),G=perms(a);
 let s1=0,s2=0,sPair=0;
 for(const p of G){
  s1+=a.filter(i=>p[i]===i).length;s2+=a.filter(i=>p[p[i]]===i).length;
  sPair+=a.filter(i=>p[i]!==i&&p[p[i]]===i).length;
 }
 if(s1!==G.length||s2!==s1+sPair||s2!==2*G.length)throw Error('2-cycle bias');
 console.log('Natural permutation action',n,'Bias multiplier',s2/G.length);
}
for(const q of [3,4,5,8,15,16,24,120]){
 const a=Array.from({length:q},(_,i)=>i).filter(r=>gcd(r,q)===1);
 console.log({q,units:a.length,squareRootsOfOne:a.filter(x=>(x*x-1)%q===0).length});
}
