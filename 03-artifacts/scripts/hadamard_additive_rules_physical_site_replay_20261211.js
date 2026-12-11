// node: independently simulate GF(2) observation spaces using BigInt.
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pow2=d=>(d&(d-1))===0;
const lb=d=>d&-d;
const pivot=x=>x.toString(2).length-1;
const put=(b,x)=>{while(x){const j=pivot(x);if(!b[j]){b[j]=x;return true;}x^=b[j];}return false;};
const inSpan=(b,x)=>{while(x){const j=pivot(x);if(!b[j])return false;x^=b[j];}return true;};
let checks=0;
for(let h=1;h<=64;h++)for(const eps of [0,1]){
  const n=h+1, mask=(1n<<BigInt(h))-1n;
  const M=x=>((x<<1n)^(x>>1n)^(eps?x:0n))&mask;
  let basis=Array.from({length:h},(_,i)=>1n<<BigInt(i));
  const powers=[basis];
  for(let k=1;k<h;k++){basis=basis.map(M);powers.push(basis);}
  let best=Infinity;
  for(let i=1;i<=h;i++){
    const d=gcd(n,i);
    const a=eps? (d===1?0:d===3?2:-1) : (pow2(d)?d-1:-1);
    const pred=a<0?Infinity:Math.max(h-a,a+1);
    const rows=[];let got=Infinity;
    for(let j=0;j<h;j++){
      put(rows,powers[j][i-1]);
      if(powers[j].every(x=>inSpan(rows,x))){got=j+1;break;}
    }
    if(got!==pred)throw Error([h,eps,i,d,pred,got]);
    best=Math.min(best,got);checks++;
  }
  const pred=eps?((n%3===0&&n>=6)?h-2:h):pow2(n)?n/2:n-lb(n);
  if(best!==pred)throw Error([h,eps,best,pred]);
}
console.log(checks);
