# Carmichael insertion isolation forces 256 squared odd primes

December 10, 2026. Use the hypotheses and exact refund rule of [Gauss's 32-case certificate](carmichael_insertion_isolation_sixteen_squared_primes_20261210.md): fix the odd part of a totient, and consider an odd support which uniquely minimizes the two-adic cost and admits no one-prime insertion at cost \(+1\). Its odd representative \(u\) must have **at least 256 distinct squared primes**, of which **at least 251 are \(3\bmod4\)**. The product of the 256 certified prime squares alone is \(>10^{14360}\) in every exponent case. This is a bound under the insertion-only hypothesis and unique-minimum assumption, not a bound claimed for unrestricted Carmichael's conjecture.

## A bounded search, exact acceptance

Retain the 32 disjoint cases in the exponents of \(3,7,43\), with the same exact refund checks at the finite boundaries and the same lower exponents for unbounded cases. The initial deterministic search produces 32 certified squares. Thereafter, a fixed xorshift sequence proposes a squarefree product of up to six already certified fresh primes, weighted toward early primes, together with an allowed divisor of the residual \(3,7,43\) powers. The proposal is \(q=1+2f\). Selection by a seeded search changes no mathematical inference: a successful \(q\) is absent from the certificate's current pool, comes with the complete factorization of \(q-1\), and is accepted only by the original Lucas witness check. It must belong to the hypothetical support or it would give a forbidden unit insertion. Its odd Euler factor uses only already forced primes, so the strict cheaper-deletion test forces it to be squared. All its parents, including any base exchange that introduced them, are checked in order by the original validator.

The minimum number of cost-one primes in the certificate is 251, in the A=2, C=2 cases with B=3 or 4; the smallest squared product has 14,361 decimal digits (case A≥3, B=4, C=2). The hardest case by proposal count was A=B=2, C≥5; it used 200,972 proposals. The tests below assert the certified bounds independently of how many proposals failed. Counts of primes not needed by the proof are not assumed. There is no claim that the procedure can be continued to arbitrary size.

## Reproduce

In the original runner, keep all proof checks. Change the deterministic product and candidate cutoffs from \(10^{18},10^{19}\) to \(10^{65},10^{66}\), respectively. The optional small-prime sieve below was used for speed and rejects only composites; put it after the \(n\le1000\) branch in `lucas` and before the modular exponentiations.

~~~js
if ([5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,
     53n,59n,61n,67n,71n,73n,79n,83n,89n,97n].some(p=>n%p===0n))
  return false;
~~~

Then replace the original final case loop with the extension and verification below.

~~~js
function extended(A,B,C,goal){
 const old=closure3(A,B,C,Math.min(29,goal-3)), [base,path]=old;
 const anchor=[3n,7n,43n],R=[A[0]-1,B[0]-1,C[0]-1];
 let gen=[...base.map(x=>BigInt(x[0])), ...path.map(x=>BigInt(x[0]))], seen=new Set([...anchor,...gen]), tried=new Set();
 let seed=(0x9e3779b9 ^ (A[0]<<12) ^ (B[0]<<6) ^ C[0]); const pick=m=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%m};
 let attempts=0;
 while(seen.size<goal && attempts<2000000){
  attempts++;const abc=R.map(v=>pick(v+1)), k=1+pick(Math.min(6,gen.length)), f=new Set();
  while(f.size<k)f.add(gen[Math.min(pick(gen.length),pick(gen.length))]);
  const parents=[...f];
  let q=2n*parents.reduce((a,p)=>a*p,1n)*anchor.reduce((a,p,i)=>a*p**BigInt(abc[i]),1n)+1n;
  if(q>10n**200n||seen.has(q)||tried.has(q))continue;tried.add(q);
  if(!lucas(q,[2n,...parents,...anchor.filter((p,i)=>abc[i]>0)]))continue;
  path.push([String(q),parents.map(String),abc]); seen.add(q);gen.push(q);
 }
 const final=[base,path,seen.size];validate(A,B,C,final);if(final[2]!==goal)throw Error("stopped "+final[2]);
 return [final,attempts];
}
for(const A of [[2,true],[3,false]])for(const B of [[2,true],[3,true],[4,true],[5,false]])
for(const C of [[2,true],[3,true],[4,true],[5,false]]){
 const [z,tries]=extended(A,B,C,256);
 let P=3n*7n*43n,k=3;
 for(const [q,row] of z[0]){P*=BigInt(q);if(row[1]===1)k++;}
 for(const [q] of z[1]){P*=BigInt(q);k++;}
 const d=(P*P).toString().length;
 if(z[2]!==256||k<251||d<14361)throw Error(JSON.stringify([A,B,C,k,d]));
 console.log([A[0],B[0],C[0],z[2],tries,k,d].join(" "));
}
~~~

One can view the proof as building a finite directed graph of prime dependencies, from the exact anchor exchanges outward. Larger parent products are helpful for finding candidates, but neither their frequency nor the eventual existence of more nodes is used to certify any accepted node.
