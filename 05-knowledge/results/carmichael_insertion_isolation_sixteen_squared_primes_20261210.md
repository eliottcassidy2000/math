# Carmichael: a unique insertion-isolated minimum needs sixteen squared primes

This extends [Cauchy's four-prime obstruction](https://github.com/eliottcassidy2000/math/commit/8c84199ee1ca937d054c3e2537cf6ffa62b14e0d). Fix the odd part of a totient. If an odd support is the unique global minimum of the two-adic cost and has no one-prime insertion at cost +1, then its odd representative contains **at least sixteen distinct primes to exponent at least two**. This concerns the insertion-only obstruction, not a proof of Carmichael's conjecture or an improvement to numerical bounds for a hypothetical counterexample.

## Closure rule

For the original odd representative u, write R=u/rad(u), and write c(p)=v₂(p−1), f(p)=oddpart(p−1). The invariants are odd totient part D=R∏ f(p) and cost Σ c(p). If a known support prime q has f(q) supported on other known primes, then q² divides u: otherwise deleting q and putting its Euler-factor refund into the retained residual would strictly lower the cost. In this rule q cannot divide f(q).

Every prime q satisfying q≡3 mod 4 and f(q)|R is forced into the support, or it would give the forbidden unit insertion. If all prime factors of f(q) are already forced, then q is not merely forced: the preceding deletion rule forces q²|u. Thus it supplies a new residual factor for subsequent insertions.

The base primes 3, 7, 43 follow in sequence: 3 needs no residual, 7 needs 3, and 43 needs 3·7. The odd part of each Euler factor is supported on the preceding primes; the deletion rule squares each one.

## Finite certificate for all exponents

Let A,B,C be the actual exponents of 3,7,43, respectively. Split A into 2 or ≥3; split B and C into 2,3,4,≥5. These 32 disjoint cases cover the unbounded exponent space. The code retains lower exponents to generate insertions, and it never removes a row unless that exponent is exact in the case.

First, find forced primes with odd demand 3^a 7^b 43^d. Allow ordinary insertion of cost one, or remove any subset of the three base primes and add one prime of the same total cost. All three base costs are one. Add their odd Euler refunds to the initial residual exponents. For removed rows the demand must exactly consume the refunded exponent, and for retained rows it need only fit the lower bound. This is Cauchy's exact exchange test. A missing candidate would contradict either no unit insertion or uniqueness of the minimum. Each forced prime has smooth odd demand on the original three, so the deletion argument squares it.

Second, close under primes 1+2×(old residual divisor)×(product of up to four distinct new squared primes). A candidate uses each fresh prime at most once and hence never assumes a third power. Every accepted prime is forced and squared by the same two rules. The replay verifies each selected certificate independently of any completeness claim about its prime search. In all 32 cases it reaches at least 16 squared primes. For example in the case A=2, B=2, C≥5, the base exchange produces 127, 5419, 10837, and 77659; then the old residual 3·7·43 and new residual 10837 force 19571623, since 19571623−1=2·10837·903.

The base primes in the bounded search are checked by trial division. Each potentially large q has an explicit complete factorization of q−1 into previously proved primes. For each prime divisor p of q−1 the code checks a witness a with a^(q−1)=1 mod q and gcd(a^((q−1)/p)−1,q)=1. For every prime divisor l of q, these witness orders collectively force q−1|l−1, showing q is prime. Failure to find such a witness within the tested short list only skips that candidate, never asserts it composite. No pseudoprime acceptance or floating-point primality cutoff is used for the large candidates.

## Runnable certificate

~~~js
function isprime(p){if(p<2)return false;if(p%2===0)return p===2;for(let k=3;k*k<=p;k+=2)if(p%k===0)return false;return true;}
function forced(A,B,C){
 const p=[3,7,43],fs=[[0,0,0],[1,0,0],[1,1,0]],r=[A[0]-1,B[0]-1,C[0]-1],finite=[A[1],B[1],C[1]];
 let seen=new Map();
 for(let mask=0;mask<8;mask++){
  if(p.some((q,i)=>((mask>>i)&1)&&!finite[i]))continue;
  let rem=0;for(let i=0;i<3;i++)rem+=(mask>>i)&1;
  let H=r.map((v,i)=>v+fs.reduce((s,x,j)=>s+((mask>>j)&1)*x[i],0));
  let lo=H.map((h,i)=>(mask>>i)&1?h:0);
  for(let a=lo[0];a<=H[0];a++)for(let b=lo[1];b<=H[1];b++)for(let c=lo[2];c<=H[2];c++){
   let q=1+2**(rem||1)*3**a*7**b*43**c;
   if(q>1e10||p.includes(q)||seen.has(q)||!isprime(q))continue;
   seen.set(q,[mask,rem||1,a,b,c]);
  }
 }
 return [...seen].sort((a,b)=>a[0]-b[0]);
}
function gcd(a,b){a=a<0n?-a:a;while(b){let t=a%b;a=b;b=t;}return a;}
function pow(a,e,n){let z=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)z=z*a%n;return z;}
function lucas(n,fac){
 if(n<=1000n)return isprime(Number(n)); // all supplied factors were already certified
 if(pow(2n,n-1n,n)!==1n||pow(3n,n-1n,n)!==1n)return false;
 for(let q of new Set(fac)){
  let ok=false;
  for(let a=2n;a<=25n;a++)if(pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/q,n)-1n,n)===1n){ok=true;break;}
  if(!ok)return false;
 }
 return true;
}
function closure3(A,B,C,goal){
 const p=[3n,7n,43n],r=[A[0]-1,B[0]-1,C[0]-1],b=forced(A,B,C).slice(0,goal);
 let pool=new Set([...p,...b.map(x=>BigInt(x[0]))]),gen=b.map(x=>BigInt(x[0])),path=[];
 const div=[];
 for(let a=0;a<=r[0];a++)for(let b=0;b<=r[1];b++)for(let c=0;c<=r[2];c++)div.push([3n**BigInt(a)*7n**BigInt(b)*43n**BigInt(c),[a,b,c]]);
 div.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
 const memo=new Map();
 while(pool.size<goal+3){
  const ps=[...gen].sort((a,b)=>a<b?-1:a>b?1:0);
  const prod=[];
  function builds(i,chosenprod,l){if(l.length>0)prod.push([chosenprod,l]);if(l.length===4)return;for(let j=i;j<ps.length;j++)if(chosenprod*ps[j]<10n**18n)builds(j+1,chosenprod*ps[j],[...l,ps[j]]);}
  builds(0,1n,[]);prod.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
  let best=null;
  for(const [k,pp] of prod){
   if(best&&2n*k+1n>=best[0])break;
   for(const [t,abc] of div){let q=2n*k*t+1n;if(q>=10n**19n||best&&q>=best[0])break;
      if(pool.has(q))continue;let f=[2n,...pp,...p.filter((x,i)=>abc[i]>0)];let pass=memo.get(q);if(pass===undefined){pass=lucas(q,f);memo.set(q,pass);}
      if(pass){best=[q,pp,abc];break;}
   }
  }
  if(!best)break;
  const [q,pp,abc]=best;pool.add(q);gen.push(q);path.push([String(q),pp.map(String),abc]);
 }
 return [b,path,pool.size];
}
// Verify the chosen witnesses as well as generating them.
function validate(A,B,C,Z){
 const [base,path,n]=Z;
 const anchor=[3n,7n,43n], min=[A[0]-1,B[0]-1,C[0]-1],
       exact=[A[1],B[1],C[1]], r=[[0,0,0],[1,0,0],[1,1,0]];
 const pool=new Set(anchor);
 for (const [q,[mask,c,...ab]] of base){
  const removed=anchor.map((_,i)=>!!((mask>>i)&1));
  let costs=removed.filter(Boolean).length;
  if(c!==(costs||1)||pool.has(BigInt(q))||!isprime(q))throw Error("base prime / cost");
  for(let i=0;i<3;i++){
   const allowed=min[i]+r.reduce((v,a,j)=>v+(removed[j]?a[i]:0),0);
   if(ab[i]>allowed || (removed[i]&&(!exact[i]||ab[i]!==allowed)))throw Error("refund");
  }
  if(BigInt(q)!==1n+2n**BigInt(c)*anchor.reduce((x,p,i)=>x*p**BigInt(ab[i]),1n))throw Error("identity");
  pool.add(BigInt(q));
 }
 for(const [qs,fresh,ab] of path){
  const q=BigInt(qs),f=fresh.map(BigInt);
  if(pool.has(q) || new Set(f).size!==f.length || f.some(p=>!pool.has(p)||anchor.includes(p)) || ab.some((x,i)=>x>min[i]))throw Error("residue");
  if(q!==1n+2n*f.reduce((z,p)=>z*p,1n)*anchor.reduce((z,p,i)=>z*p**BigInt(ab[i]),1n))throw Error("identity");
  if(!lucas(q,[2n,...f,...anchor.filter((_,i)=>ab[i]>0)]))throw Error("primality");
  pool.add(q);
 }
 if(pool.size!==n||n<16)throw Error("support count");
}
for(const A of [[2,true],[3,false]])for(const B of [[2,true],[3,true],[4,true],[5,false]])
for(const C of [[2,true],[3,true],[4,true],[5,false]]){
 const row=closure3(A,B,C,13);
 validate(A,B,C,row);
 console.log(A[0],B[0],C[0],row[0].length,row[1].length,row[2]);
}
~~~
