// node pollock_three_shell_local_20261210.js
'use strict';
const mod=(a,p)=>(a%p+p)%p;
function primitive(p,a,b){
    if(p===3){const u=a%3;return (!u&&(mod(2*b-a+5,9)===0||mod(2*b+a-5,9)===0))||
      (u===1&&(b===1||b===8))||(u!==0&&b%3===0);}
    if(p===5)return a!==0||b===0;
    if(p===7)return (a!==0||b!==0)&&!([0,3,5,6].includes(a)&&[2,5].includes(b));
    if(p===11)return a===0||mod(b*b-3*a*a*a,p)!==0;
    if(p===13)return a!==0||![2,3,10,11].includes(b);
    return a!==0||b!==0;
}
const primes=[3,5,7,11,13,19,23,47],T={};
for(const p of primes){
    const q=p===3?9:p;
    T[p]=Array.from({length:q},(_,M)=>{
        let c=0;for(let a=0;a<q;a++)for(let b=0;b<q;b++)
            if([0,1,2].every(j=>primitive(p,mod(a+j,q),mod(b-j*M,q))))c++;
        let e=0;
        if([3,7,19,23,47].includes(p))for(let i=0;i<3;i++)
            if([0,1,2].every(j=>i===j||primitive(p,mod(j-i,q),mod((i-j)*M,q))))e++;
        return [c,e];
    });
    console.log(p+': '+JSON.stringify([...new Set(T[p].map(x=>x.join(',')))]));
}
const frac=(a,b)=>[BigInt(a),BigInt(b)],times=([a,b],[c,d])=>[a*c,b*d],
    plus=([a,b],[c,d])=>[a*d+b*c,b*d],lt=([a,b],[c,d])=>a*d<c*b;
const rho=(M)=>{
    let z=M%2?frac(337,23808):frac(275,23808);
    for(const p of primes){
        const q=p===3?9:p,[c,e]=T[p][M%q];
        const mu=p===3?frac(45,121):p===7?frac(13720,16806):frac(p**5-p**3,p**5-1);
        z=times(z,plus(frac(c,q*q),times(frac(e,p**5),mu)));
    }
    return z;
};
let lo=0,hi=0;
for(let m=0;m<1386;m++){if(lt(rho(m),rho(lo)))lo=m;if(lt(rho(hi),rho(m)))hi=m}
if(T[3].map(x=>x.join(',')).join(';')!=='0,3;3,0;3,0;0,3;3,0;3,0;0,3;3,0;3,0'||lo!==78||hi!==49)throw Error('table or extrema');
for(let p of [7,11])console.log(p+' full table '+JSON.stringify(T[p]));
console.log(JSON.stringify([lo,hi].map(m=>{let [a,b]=rho(m);return [m,Number(a)/Number(b)]})));
