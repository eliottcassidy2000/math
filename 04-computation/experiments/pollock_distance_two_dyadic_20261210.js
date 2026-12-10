// Bracket the two endpoint orientations of the Pollock distance-two dyadic factor.
// Unknown singular tails are kept, not rounded into one class.
'use strict';
const mod=(a,m)=>(a%m+m)%m;
function squareTest(z,n){
 if(n>=0) z=mod(z,2**n);
 while(n>=2&&z%4===0){z/=4;n-=2}
 if(n>=3)return z%8===7?0:1;
 if(n>=2&&z%4===2)return 1;
 if(n>=1&&z%2&&n===2&&z%4===1)return 1;
 return -1;
}
function classify(A,B,n,m){
 if(n<2||m<1)return -1;
 if(A%2)return mod(B-(A-1)/2,2)===0?1:0;
 if(A%4===0){
    if(mod(B,2)===1)return 1;
    if(m<3)return -1;
    if(mod(B,8)!==0)return 0;
    return classify(A/4,B/8,n-2,m-3);
 }
 if(m<2)return -1;
 const U=(A-2)/2;
 if(mod(B-U,4)===0)return 1;
 if(mod(B,2)!==0)return 0;
 if(n<3)return -1;
 if(A%8===6){
   if(B%4!==0)return 0;
   if(n<4||m<3)return -1;
   return mod(B-4*((A/2-3)/4+1),8)===0?1:0;
 }
 if(mod(B,4)!==2)return 0;
 const bits=Math.min(n-1,m-1),W=A/2,H=B/2;
 let u=0;
 for(let j=0;j<bits;j++){
    const v=2**j;if(mod(W*u-10*u**3-H,2*v))u+=v;
 }
 return squareTest((W-5*u*u)/4,Math.min(n-1,bits+1)-2);
}
const depth=9,N=2**depth;
const odd={1:[43105,1523712],3:[14327,507904],5:[129005,4571136],7:[43051,1523712],
           9:[43051,1523712],11:[129005,4571136],13:[14327,507904],15:[43105,1523712]};
const even=[[377,15872],[359,15872]];
const initial=new Int8Array(N*N);
for(let a=0;a<N;a++)for(let b=0;b<N;b++)initial[a*N+b]=classify(a,b,depth,depth);
for(let M=0;M<16;M++){
 let low=0,high=0;
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){
    const x=initial[a*N+b];if(x===0)continue;
    for(const s of [-1,1]){
       const y=classify(mod(4*a+2*s,4*N),mod(8*b-2*s*M,8*N),depth+2,depth+3);
       if(x===1&&y===1)low++;if(y!==0)high++;
    }
 }
 const den=32*N*N,[u,v]=M%2?odd[M]:even[M%4/2];
 if(u*den<low*v||u*den>high*v)throw Error(JSON.stringify({M,low,high,den,u,v}));
 console.log(M+' '+low+'/'+den+' .. '+high+'/'+den);
}
const modP=(a,p)=>(a%p+p)%p;
function primitive(p,a,b){
    if(p===3){const u=a%3;return (!u&&(modP(2*b-a+5,9)===0||modP(2*b+a-5,9)===0))||
      (u===1&&(b===1||b===8))||(u!==0&&b%3===0);}
    if(p===5)return a!==0||b===0;
    if(p===7)return (a!==0||b!==0)&&!([0,3,5,6].includes(a)&&[2,5].includes(b));
    if(p===11)return a===0||modP(b*b-3*a*a*a,p)!==0;
    if(p===13)return a!==0||![2,3,10,11].includes(b);
    return a!==0||b!==0;
}

const primes=[3,5,7,11,13,19,23,47],tables={};
for(const p of primes){
    const q=p===3?9:p;
    for(const labels of [[0,2],[0,1,2]]){
        tables[p+':'+labels.length]=Array.from({length:q},(_,M)=>{
            let c=0;for(let a=0;a<q;a++)for(let b=0;b<q;b++)
              if(labels.every(j=>primitive(p,modP(a+j,q),modP(b-j*M,q))))c++;
            let e=0;if([3,7,19,23,47].includes(p))for(let i of labels)
              if(labels.every(j=>i===j||primitive(p,modP(j-i,q),modP((i-j)*M,q))))e++;
            return [c,e];
        });
    }
}
const frac=(a,b)=>[BigInt(a),BigInt(b)], mul=([a,b],[c,d])=>[a*c,b*d],
      add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d],
      lt=([a,b],[c,d])=>a*d<c*b;
const vol=(M,count)=>{
 let r=count===2?frac(...(M%2?odd[M%16]:even[M%4/2])):M%2?frac(337,23808):frac(275,23808);
 for(const p of primes){
    const q=p===3?9:p,[c,e]=tables[p+':'+count][M%q];
    const mu=p===3?frac(45,121):p===7?frac(13720,16806):frac(p**5-p**3,p**5-1);
    r=mul(r,add(frac(c,q*q),mul(frac(e,p**5),mu)));
 }
 return r;
};
let lo=[1n,1n],hi=[0n,1n],iLo=0,iHi=0;
for(let M=0;M<11088;M++){const z=sub(vol(M,2),vol(M,3));
 if(lt(z,lo)){lo=z;iLo=M}if(lt(hi,z)){hi=z;iHi=M}}
console.log(JSON.stringify([iLo,Number(lo[0])/Number(lo[1]),iHi,Number(hi[0])/Number(hi[1])]));
