# Missing Carmichael grades force cubes or higher-grade prime fans

Let \(D\) be the odd part of a totient, \(a\) the minimum occupied grade among odd preimages (\(v_2(\varphi(m))=a\)), and assume grade \(a+1\) is empty. In **every** minimizing odd preimage \(m\), put
\[
 C=\#\{q>3:q^3\mid m\},\qquad
 G=\#\{p:p^2\mid m,\ p\equiv1\bmod4\}.
\]
Then
\[
 C+\lfloor G/24\rfloor\ \ge 72.
\]
The conclusion is more precise: among [Cauchy's 72 certified high-valuation rows](https://github.com/eliottcassidy2000/math/blob/e57bd4d1e1de78d996974e163c0616bc5db35428/05-knowledge/results/cauchy_carmichael_high_valuation_support_fans_20261210.md), each either occurs cubed in \(m\), or has 24 distinct squared children of grade at least two. The child sets of different rows are disjoint. In the second case the row has \(v_q(D)\ge49\), from its own power, the 24 original grade-one child debits, and the 24 new higher-grade child debits. The important difference is that these new children are forced by replacing a column, not by increasing its valuation fan with more grade-one insertions.

## The complete column replacement

In either of Cauchy's seed branches, let \(L\) be the certified 260-prime compulsory bank excluding 3, and suppose \(q\) is one of its first 72 sorted labels. Its entire odd predecessor factor is supported on \(L\cup\{3\}\): this is immediate for \(7,13,19\), and the bank construction records it for every other label. Choose distinct padding primes \(u,v\) outside the first 72, and let
\[
 p=1+2q(q-1)uv.
\]
If \(v_q(m)=2\), primality and absence of \(p\) would allow the edit \(m\mapsto mp/(q^2uv)\). The old columns \(u,v\) stay present because they are squared, and the column \(q\) is removed entirely. Since \(p-1=2\varphi(q^2)uv\), the totient ratio is exactly two. This edit does not require any extra residual \(q\)-valuation. If \(p\) is present just once, remove it and distribute the full odd factor of \(p-1\) to the remaining predecessor primes, all of which are already present. That lowers grade by \(v_2(p-1)=1+v_2(q-1)\ge2\). Thus every certified child is squared whenever \(v_q(m)=2\). Since children are of grade at least two they are disjoint from the grade-one fan children; the replay also excludes the entire bank. If \(v_q(m)\ne2\), the row is already a cube because the bank forces its square. The disjointness and count yield the claimed inequality. This is an obstruction on a missing grade, not a claim that such a grade is impossible.

## Exact replay

The first routine is copied from Cauchy's certificate; the rest constructs and checks the 24 extra children per row. The full prime factor set of \(p-1\) is the known predecessor factors of \(q\), together with \(q,u,v\). Candidate rejection does not require a compositeness certificate. Acceptance requires a Lucas certificate with all these factors, already certified by the bank. Checksums are only for replay agreement, not part of the primality tests.

~~~js
function mandatoryBank(seed, mult, size) {
 const mod=(a,e,n)=>{let v=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)v=v*a%n;return v;};
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const lucas=(n,F)=>{
   for(const p of [5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n])if(n!==p&&n%p===0n)return false;
   for(const a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n]){
      if(mod(a,n-1n,n)!==1n)return false;
      if(F.every(p=>gcd(mod(a,(n-1n)/p,n)-1n,n)===1n))return true;
   }
   return false;
 };
 let L=[7n,seed],seen=new Set(L),rows=[];
 function offer(B,base){
   for(const d of mult){let q=B.reduce((s,x)=>s*x,d)+1n;
   if(seen.has(q)||!lucas(q,[2n,3n,...B]))continue;
   seen.add(q);rows.push([q,d,B]);if(base)L.push(q); }
 }
 for(let a=0;a<L.length&&L.length<size;a++){
  offer([L[a]],true);
  for(let b=0;b<a&&L.length<size;b++){
   offer([L[a],L[b]],true);
   for(let c=0;c<b&&L.length<size;c++)offer([L[a],L[b],L[c]],true);
  }
 }

 return {L,rows,mod,gcd,lucas};
}
for(const seed of [13n,19n]){
 const {L,rows,lucas}=mandatoryBank(seed,seed===13n?[6n]:[6n,18n],260);
 const pred = new Map([[7n,[2n,3n]],[13n,[2n,3n]],[19n,[2n,3n]]]);
 for(const [q,d,B] of rows)pred.set(q,[2n,3n,...B]);
 L.sort((a,b)=>a<b?-1:a>b?1:0);
 const seen=new Set(L);seen.add(3n);
 const pads=L.slice(72);
 let counts=[0,0], last=[0,0], h=0n;
 for(const q of L.slice(0,72)){
  let k=0;
  for(let i=1;i<pads.length&&k<24;i++)for(let j=0;j<i&&k<24;j++){
   const p=1n+2n*q*(q-1n)*pads[i]*pads[j];
   if(seen.has(p)||!lucas(p,[...new Set([...pred.get(q),q,pads[i],pads[j]])])) continue;
   seen.add(p);k++;counts[q===13n?1:0]++;last=[i,j];h=(h*1000003n+p)%1000000007n;
  }
  if(k!==24)throw Error("quota "+q+" "+k);
 }
 const expected=seed===13n?[1704,24,63,1,61275184n]:[1728,0,41,29,86400199n];
 if([...counts,...last,h].some((x,i)=>x!==expected[i])) throw Error("replay");

}
~~~
