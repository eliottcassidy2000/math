const ok=(x,s)=>{if(!x)throw Error(s);};
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
function units(q){return Array.from({length:q},(_,i)=>i).filter(x=>gcd(x,q)===1);}
function pow(x,k,q){let a=1;while(k){if(k%2)a=a*x%q;x=x*x%q;k=Math.floor(k/2);}return a;}
function pisano(q){let a=0,b=1,j=0;do{[a,b]=[b,(a+b)%q];j++;}while(a!==0||b!==1);return j;}
for(const [q,phi,square,period] of [[24,8,8,24],[25,20,2,100],[600,160,16,600]]){
 const us=units(q);ok(us.length===phi&&us.filter(a=>a*a%q===1).length===square,'wrong square channel');
 ok(pisano(q)===period,'wrong Pisano period');
 console.log({q,phi,square,pisano:period});
}
const tap4=[1,-3,3,-1],tap9=[1,-5,4,1,0,5,-8,-1,3];
for(const a of [tap4,tap9])for(let j=0;j<=2;j++)ok(a.reduce((s,x,k)=>s+x*(k+1)**j,0)===0,'moment');
const weight=(a,m)=>a.reduce((s,x,k)=>s+((m%(k+1)===0)?(k+1)*x:0),0);
ok(weight(tap4,1)===1&&weight(tap4,2)===-5&&weight(tap9,1)===1&&weight(tap9,2)===-9,'prime rows');
const L=2520;
for(const q of [1,24,25,600]){
 const us=q===1?[1]:units(q), H=Array.from({length:20},(_,m)=>q===1?1:us.filter(x=>pow(x,m,q)===1).length);
 let t=0,v=0;for(let m=1;m<=L;m++){t+=weight(tap9,m)*H[m%20];v+=weight(tap4,m)*H[m%20];}
 ok(!t,'mean not zero across wheel');
 console.log({q,tap9MeanNumerator:t,cubicMean:v/(L*us.length)});
}
// Exact rational lower bound, after dividing the spectral margin by sqrt(25/24).
const I=x=>[BigInt(x),1n],F=(x,y)=>[BigInt(x),BigInt(y)],A=([a,b],[c,d])=>[a*d+b*c,b*d],M=([a,b],[c,d])=>[a*c,b*d];
const neg=([a,b])=>[-a,b], S=(a,b)=>A(a,neg(b)), inv=([a,b])=>[b,a];
const gamma=F(14135,1000);
const low=S(F(824,10000),M(F(20207,10000),F(46192,1000000)));
const weight1=M(I(2),inv(A(M(gamma,gamma),F(1,4))));
const gain=S(S(F(20206,10000),F(207,10000)),M(gamma,F(1,24)));
const bound=A(low,M(weight1,gain));
ok(S(bound,F(31,10000))[0]>0n,'not positive enough');
console.log('Certified margin after division by sqrt(25/24)',Number(bound[0])/Number(bound[1]));
