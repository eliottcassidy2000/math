
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const v2=a=>{let i=0;while((a&1n)===0n){a/=2n;i++}return i};
function invariants(a1,a2,a3,a4,a6){
 const b2=a1*a1+4n*a2,b4=2n*a4+a1*a3,b6=a3*a3+4n*a6,b8=a1*a1*a6+4n*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4;
 return [b2*b2-24n*b4,-b2*b2*b8-8n*b4**3n-27n*b6*b6+9n*b2*b4*b6];
}
function check(a,b){
 const c=-a-b,t=v2(b),J=a*a+a*b+b*b,L=(a*b*c)**2n;
 const [C,D]=invariants(0n,b-a,0n,-a*b,0n);
 if(C!==16n*J||D!==16n*L||4n*J**3n-27n*L!==(a-b)**2n*(a+2n*b)**2n*(2n*a+b)**2n)throw Error("source");
 const num=256n*J**3n,g=gcd(num,L),n=num/g;
 if(n!==(1n<<BigInt(Math.max(8-2*t,0)))*J**3n||num<=L)throw Error("height");
 if(t<4)return 0;
 const A=(b-a-1n)/4n,B=-a*b/16n,[C1,D1]=invariants(1n,A,0n,B,0n);
 if(C1!==J||D1!==L/256n||v2(D1)!==2*t-8)throw Error("change");
 if(t>=5){
 const roots=[0n,1n].filter(y=>((y*y+y+A)&1n)===0n);
 if((roots.length===2)!==((a&7n)===7n))throw Error("node");
 }
 return 1;
}
let all=0,modif=0;for(let a=-127n;a<=127n;a++)for(let b=-256n;b<=256n;b+=2n){if((a&3n)!==3n||!b||!a||a===-b||gcd(a,b)!==1n)continue;all++;modif+=check(a,b);}
console.log({all,modif});
