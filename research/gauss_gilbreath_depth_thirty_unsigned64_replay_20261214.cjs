// node ... [cutoff=1000000000000000000]
const LIMIT=BigInt(process.argv[2]||"18446744073709551399");
const gaps=[3,4,5,4,5,4,3,2,1,2,3,4,5,1,5,1,5,4,5,1,5,1,5,4,5,4,5,4,5,1,2];
let offs=[0];for(const g of gaps)offs.push(offs[offs.length-1]+2*g);
const primes=[];for(let p=2;p<=251;p++)if(primes.every(q=>q*q>p||p%q))primes.push(p);
function pow(a,e,n){let y=1n;a%=n;for(;e;e>>=1n,a=a*a%n)if(e&1n)y=y*a%n;return y}
function prime(n){
 if(n<2n)return false;
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(n===p)return true;if(n%p===0n)return false}
 let s=0,e=n-1n;while(!(e&1n))e>>=1n,s++;
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
  if((a%=n)===0n)continue;
  let x=pow(a,e,n),hit=x===1n||x===n-1n;
  for(let j=1;j<s&&!hit;j++){x=x*x%n;hit=x===n-1n}
  if(!hit)return false;
 }
 return true;
}
if(LIMIT+216n>=1n<<64n)throw Error("deterministic test requires n<2^64");
function one(run){
 const wheel=primes.map(p=>[p,BigInt(p),Array.from({length:p},(_,i)=>run.every(j=>(i+j)%p!==0))]);
 const results={baseMode:41,path:[],candidates:0,after251:0,allTargetPrimes:[],actual:[],firstFailureHistogram:[]};
 for(let n=3n;n<=251n&&n<=LIMIT;n+=2n)if(run.every(o=>prime(n+BigInt(o))))results.allTargetPrimes.push(String(n));
 let M=1n, R=[0n];for(const [p,P,good] of wheel){
  if(p>41)break;const U=[];
  for(const r of R)for(let k=0;k<p;k++){const x=r+BigInt(k)*M;if(x<=LIMIT&&good[Number(x%P)])U.push(x)}
  R=U;M*=P;results.path.push([p,R.length]);
 }
 const next=wheel.filter(x=>x[0]===43||x[0]===47);
 const sieve=wheel.filter(x=>x[0]>47);
 function test(n){
  if(n<=251n)return;results.candidates++;
  for(const [p,P,good] of sieve)if(!good[Number(n%P)])return;
  results.after251++;
  for(let i=0;i<run.length;i++)if(!prime(n+BigInt(run[i]))){results.firstFailureHistogram[i]=(results.firstFailureHistogram[i]||0)+1;return;}
  results.allTargetPrimes.push(String(n));
 }
 function add(r,m,k){
  if(k===next.length){const [p,P,good]=sieve[0], [q,Q,good2]=sieve[1]; let a=Number(r%P),b=Number(r%Q),dm=Number(m%P),dn=Number(m%Q);for(let n=r;n<=LIMIT;n+=m,a=(a+dm)%p,b=(b+dn)%q){if(good[a]&&good2[b])test(n);}return;}
  const [p,P,good]=next[k];
  let x=r;let j=Number(r%P),mi=Number(m%P);
  for(let i=0;i<p&&x<=LIMIT;i++,x+=m,j=(j+mi)%p)if(good[j])add(x,m*P,k+1);
 }
 for(const r of R)add(r,M,0);
 const set=new Set(run);
 for(const n of results.allTargetPrimes){
  let a=true;for(let k=2;k<run.at(-1);k+=2)if(!set.has(k)&&prime(BigInt(n)+BigInt(k))){a=false;break;}
  if(a)results.actual.push(n)
 }
 return results;
}

// Starts through 251 are not constrained by nonzero residues at every sieve prime.
// They in fact have no window of 31 consecutive gaps all at most ten.
const initial=[];for(let n=2;n<=600;n++)if(initial.every(p=>p*p>n||n%p))initial.push(n);
for(let i=1;initial[i]<=251;i++){
 if(i+31>=initial.length)throw Error("small-window prefix too short");
 if(Array.from({length:31},(_,k)=>initial[i+k+1]-initial[i+k]).every(g=>g<=10))throw Error("unexpected small cap-ten window");
}
const results=[one(offs),one(offs.map(x=>offs.at(-1)-x).reverse())];
console.log(JSON.stringify(results));
if(results.some(x=>x.allTargetPrimes.length))throw Error("positive case requires independent primality certification");
if(LIMIT===18446744073709551399n){
 const expected=[[29012518,843,[656,147,30,8,2]],[29011448,822,[631,156,29,3,2,1]]];
 const actual=results.map(x=>[x.candidates,x.after251,x.firstFailureHistogram]);
 if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error("unexpected census");
}
