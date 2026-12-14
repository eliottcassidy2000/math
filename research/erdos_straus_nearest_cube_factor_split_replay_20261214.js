// Exact integer replay in JavaScript's safe integer range (d <= 185).
const gcd = (a,b) => b ? gcd(b,a%b) : a;
const primes=[];
const cut=185**3, composite=new Uint8Array(cut+1);
for(let i=2;i<=cut;i++) if(!composite[i]) {
  primes.push(i);
  if(i*i<=cut) for(let k=i*i;k<=cut;k+=i) composite[k]=1;
}
function divisors(n) {
  const out=[1];
  for(const p of primes) {
    if(p*p>n) break;
    if(n%p) continue;
    const old=out.slice();
    for(let z=p;n%p===0;z*=p) {
      n/=p;
      for(const a of old) out.push(a*z);
    }
  }
  if(n>1) out.push(...out.map(a=>a*n));
  return out;
}
const counts={}, hits=[];
for(let d=2;d<=185;d++) for(let j=1;j<=20;j++) {
  if((d**3-1)%j) continue;
  const m=(d**3-1)/j, q=m-d;
  if(m<4||q<2||composite[q]) continue;
  const Y=q*q-d*q+d*d-j;
  // Equivalent to q^3 = mY-1 using BigInt, including large q.
  if(BigInt(q)**3n !== BigInt(m)*BigInt(Y)-1n) throw Error("row");
  if(!Number.isSafeInteger(Y)||Y<=q||Y>q*q) continue; // exact overlap q
  counts[j]=(counts[j]||0)+1;
  const ds=divisors(Y), byResidue=new Map();
  for(const a of ds) {
    const bucket=byResidue.get(a%q)||[];
    bucket.push(a);
    byResidue.set(a%q,bucket);
  }
  for(const a of ds) for(const c of byResidue.get((q-a%q)%q)||[]) {
    if(a>c||c>Math.floor(Y/a)||Y%(a*c)||gcd(a,c)!==1) continue;
    hits.push({d,j,m,q,Y,a,c,k:(a+c)/q,h:Y/(a*c)});
  }
}
console.log(JSON.stringify({counts,hits},null,2));