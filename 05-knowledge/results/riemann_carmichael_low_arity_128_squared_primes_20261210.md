# Carmichael insertion isolation forces 128 squared primes at arity three

2026-12-10. For a fixed odd totient part, suppose an odd preimage is the **unique** minimizer of the two-adic cost among odd supports, and admits **no absent cost-one prime by direct insertion**. Then it has at least **128 distinct prime divisors to exponent at least two**. At least **123** of the certified primes are \(3\bmod4\). Every non-anchor insertion in this certificate spends at most **three** previously forced non-anchor primes, each once. This strengthens the [sixteen-squared-prime certificate](https://github.com/eliottcassidy2000/math/commit/6466d73e), not [Pomerance's classical singleton-totient problem](https://math.dartmouth.edu/~carlp/PDF/carmichaelconjecture.pdf) or its numerical record.

## Why the steps are forced

Write \(u=R\operatorname{rad}(u)\), \(S=\operatorname{supp}(u)\), \(c(p)=v_2(p-1)\), and \(f(p)=(p-1)/2^{c(p)}\). Fix \(D=R\prod_{p\in S}f(p)\) and minimize \(\sum_{p\in S}c(p)\). If a known \(p\in S\) has all the prime factors of \(f(p)\) in \(S\setminus\{p\}\), then \(p^2\mid u\): otherwise remove \(p\) and refund \(f(p)\) into the surviving reservoir to reduce cost. This applies in succession to \(3,7,43\): their respective demands \(1,3,3\cdot7\) fit the known residual factors and cost one, so absence is forbidden.

Write actual anchor exponents as \(A,B,C\). Split \(A\) into \(2,\ge3\), and each of \(B,C\) into \(2,3,4,\ge5\). For each of the 32 cases, work with the anchor residual lower bounds \(a-1,b-1,c-1\). There are two allowable ways to certify a new prime.

1. From just the anchors, remove a subset whose exponents in the case are exact, refund their \(f(p)\), and add one prime of the same positive total cost, or take a direct unit insertion when the removed subset is empty. In the exchange the new demand must equal the entire refunded residual exponent on any removed row; on retained rows use only the certified lower bound. If the new prime is absent, the exchange gives a different minimizing support (or the empty-removal case contradicts insertion isolation). Thus it is present; its odd demand has only already-certified anchor factors, so it is squared. These are tests on the **original** support; the hypothetical exchanges are never performed together.
2. From earlier squared primes use \(p=1+2d\), where \(d\) is the product of a divisor from the certified anchor reservoir and up to three **distinct non-anchor** primes already certified. If prime, it is forced by insertion isolation and squared by the deletion rule. No step assumes a third power at a newly forced prime.

Candidates are visited in increasing order among the currently available insertion products. The two-arm first pass (arity at most two, cutoff \(10^{20}\)) reaches 128 in 21 cases. The other eleven use a three-arm pass with cutoff \(10^{45}\). The largest chosen prime is \(19023760562201253795145980603516234559<10^{38}\). The minimum number of cost-one primes among the 32 verified banks is 123. As a redundant check, the product of the squares in every bank has at least 1,743 decimal digits. These figures are constraints on this isolated-minimum model, not an argument that closure is infinite or that the true first gap is absent.

## Runnable exact certificate

Every accepted prime is certified from the complete factorization of its predecessor. For each prime divisor \(r\) of \(p-1\), choose a witness \(x\) with \(x^{p-1}=1\bmod p\) and \(\gcd(x^{(p-1)/r}-1,p)=1\). For each prime divisor \(\ell\) of \(p\), the orders of these witnesses force every prime-power divisor of \(p-1\) into \(\ell-1\). Thus \(\ell\ge p\), proving primality. Failure to find a witness only skips a candidate. A separate replay validates accounting, factorizations, and witnesses in each generated bank without trusting its priority order or treating a failed test as evidence of compositeness. In the code `lo` contains lower **actual exponents**, not residual exponents, and `exact` says which anchors may be removed.

~~~js

const base=[3n,7n,43n],F=[[0,0,0],[1,0,0],[1,1,0]],small=[3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n];
function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b];}return a;}
function pow(a,e,m){let x=1n;while(e){if(e&1n)x=x*a%m;a=a*a%m;e>>=1n;}return x;}
const is=new Map();
function prove(q,fac){if(is.has(q))return is.get(q);let ok=true;
for(const p of small)if(q!==p&&q%p===0n){ok=false;break;}
if(ok&&pow(2n,q-1n,q)!==1n)ok=false;
if(ok)for(const p of new Set(fac)){let yes=false;for(let a=2n;a<=80n&&!yes;a++)if(pow(a,q-1n,q)===1n&&gcd(pow(a,(q-1n)/p,q)-1n,q)===1n)yes=true;if(!yes){ok=false;break;}}
is.set(q,ok);return ok;}
class Heap{a=[];push(x){let a=this.a,i=a.length;a.push(x);while(i){let j=(i-1)>>1;if(a[j][0]<=x[0])break;a[i]=a[j];i=j;}a[i]=x;}
pop(){let a=this.a,min=a[0],x=a.pop();if(!a.length)return min;let i=0;while(2*i+1<a.length){let j=2*i+1;if(j+1<a.length&&a[j+1][0]<a[j][0])j++;if(a[j][0]>=x[0])break;a[i]=a[j];i=j;}a[i]=x;return min;}}
function visit(lo,exact,degree,goal,cap=10n**24n){
const bank=new Map(base.map(q=>[q,null])),res=lo.map(x=>x-1);
const div=(low,hi)=>{let l=[];for(let i=low[0];i<=hi[0];i++)for(let j=low[1];j<=hi[1];j++)for(let k=low[2];k<=hi[2];k++)l.push([[i,j,k],3n**BigInt(i)*7n**BigInt(j)*43n**BigInt(k)]);return l;};
for(let m=0;m<8;m++){let ix=[0,1,2].filter(i=>m>>i&1);if(ix.some(i=>!exact[i]))continue;let hi=res.map((v,i)=>v+ix.reduce((a,j)=>a+F[j][i],0)),qmin=hi.map((v,i)=>m>>i&1?v:0),c=ix.length||1;
for(const [ex,d] of div(qmin,hi)){let q=1n+(2n**BigInt(c))*d;if(!bank.has(q)&&q<=cap&&prove(q,[2n,...base.filter((_,i)=>ex[i])]))bank.set(q,[m,c,ex,[]]);}}
let words=div([0,0,0],res),heap=new Heap(),added=new Set(bank.keys()),fresh=[...bank.keys()].filter(q=>!base.includes(q));
function add(r){let sets=[[r]];if(degree>=2)for(const s of fresh)if(s!==r)sets.push([r,s]);if(degree>=3)for(let i=0;i<fresh.length;i++)if(fresh[i]!==r)for(let j=0;j<i;j++)if(fresh[j]!==r)sets.push([r,fresh[i],fresh[j]]);
for(const fac of sets){let A=fac.reduce((x,y)=>x*y,1n);for(const [ex,d] of words){let q=2n*A*d+1n;if(q>cap||added.has(q))continue;added.add(q);heap.push([q,0,1,ex,fac]);}}}
for(const r of fresh)add(r);
while(bank.size<goal&&heap.a.length){let [q,m,c,ex,fac]=heap.pop();if(!prove(q,[2n,...base.filter((_,i)=>ex[i]),...fac]))continue;bank.set(q,[m,c,ex,fac]);add(q);fresh.push(q);}
return [...bank];
}
function verify(lo,exact,certificate){
 const known=new Set(base);
 if([2n,...base].some(q=>{for(let p=2n;p*p<=q;p++)if(q%p===0n)return true;return false;}))throw Error("anchors");
 let ones=3;
 for(const [q,item] of certificate.slice(3)){
  if(known.has(q)||!item)throw Error("distinct");
  const [mask,w,exp,ps]=item;
  const rem=[0,1,2].filter(i=>mask&(1<<i));
  if (ps.length>3 || new Set(ps).size!==ps.length || ps.some(p=>base.includes(p)||!known.has(p)) ||
      (ps.length&&mask) || w!==(rem.length||1) || rem.some(i=>!exact[i]))throw Error("birth shape");
  for(let i=0;i<3;i++){const a=lo[i]-1+rem.reduce((v,j)=>v+F[j][i],0);
   if(exp[i]<0||exp[i]>a||(rem.includes(i)&&exp[i]!==a))throw Error("row account");}
  let fact=Array(w).fill(2n);
  for(let i=0;i<3;i++)for(let j=0;j<exp[i];j++)fact.push(base[i]);
  fact.push(...ps);
  if(fact.reduce((a,b)=>a*b,1n)!==q-1n)throw Error("factorization"); 
  for(const r of new Set(fact)){let certified=false;
   for(let x=2n;x<=80n;x++)if(pow(x,q-1n,q)===1n&&gcd(pow(x,(q-1n)/r,q)-1n,q)===1n){certified=true;break;}
   if(!certified)throw Error("witness");
  }
  known.add(q);ones+=+(w===1);
 }
 if(known.size<128)throw Error("growth"); 
 return ones;
}
let rows=0,pairRows=0,minOnes=Infinity,minDigits=Infinity,maxPrime=0n;
for(const a of [2,3])for(const b of [2,3,4,5])for(const c of [2,3,4,5]){
 const lo=[a,b,c], exact=[a===2,b<5,c<5];
 let bank=visit(lo,exact,2,128,10n**20n);
 if(bank.length>=128)pairRows++;
 else bank=visit(lo,exact,3,128,10n**45n);
 minOnes=Math.min(minOnes,verify(lo,exact,bank));
 minDigits=Math.min(minDigits,String(bank.reduce((m,[p])=>m*p*p,1n)).length);
 for(const [p] of bank)if(p>maxPrime)maxPrime=p;
 rows++;
}
if(rows!==32||pairRows!==21||minOnes!==123||minDigits!==1743||
   maxPrime!==19023760562201253795145980603516234559n)throw Error("summary");
console.log(rows,pairRows,minOnes,minDigits,maxPrime.toString());
~~~


## Connection to the frontier

The [Erdős #7 bank replay](https://github.com/eliottcassidy2000/math/commit/7b5231979941bf9af30e5fcc2ea81ed2347d96b5) motivates separating exact row conditions from a search ordering: here retained anchor rows get only lower bounds, while a spent anchor must be known exactly. For [Carmichael's connected exchange expansion](https://github.com/eliottcassidy2000/math/commit/3acdc82a), the certificate makes a different statement: a unique minimum with a small squared core cannot be insertion-isolated. It does not bound the radius of a connected grade-one exchange at a large core. That remains the next arithmetic test rather than extrapolating these finite prime births.
