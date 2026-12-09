const sum=(p,e)=>{let z=1n,t=1n;for(let i=0;i<e;i++){t*=p;z+=t;}return z};
const prime=n=>{if(n<2n)return false;if(n%2n===0n)return n===2n;for(let j=3n;j*j<=n;j+=2n)if(n%j===0n)return false;return true;};
function solve(K){
 let found=[],attempts=0;
 function rec(A,B,k,lo){
  const D=12n*A-11n*B;if(D<=0n)return;
  if(k===0){if(D===60n)found.push(A);return;}
  if(k===1){const n=11n*B+60n;if(n%D===0n){const p=n/D;if(p>=lo&&prime(p))rec(A*p,B*(p+1n),0,p+1n);}return;}
  for(let p=lo;12n*A*p**BigInt(k)-60n<=11n*B*(p+1n)**BigInt(k);p+=2n){
   attempts++;if(prime(p))for(let e=1;e<=k;e++)rec(A*p**BigInt(e),B*sum(p,e),k-e,p+2n);
  }
 }
 rec(1n,1n,K,13n);
 return [K,found.map(String).sort().join(','),attempts];
}
const expected=['71','1391,731','',''];
for(let k=1;k<=4;k++){const r=solve(k);if(r[1]!==expected[k-1])throw Error('incomplete or extra solutions');console.log(r);}
const aliquot=x=>{let t=0;for(let d=1;d*d<=x;d++)if(x%d===0)t+=d+(d*d===x?0:x/d);return t-x;};
for(const [a,b] of [[220,284],[2620,2924],[5020,5564]])if(aliquot(a)!==b||aliquot(b)!==a)throw Error('amicable pair');
let seq=[820];while(seq.at(-1)>0)seq.push(aliquot(seq.at(-1)));
if(String(seq)!=='820,944,916,694,350,394,200,265,59,1,0')throw Error('820 orbit');
console.log('820 trajectory',seq.join(' -> '));