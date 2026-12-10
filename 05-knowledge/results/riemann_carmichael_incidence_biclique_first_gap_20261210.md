# A Carmichael first-gap obstruction needs a \(K_{32,32}\) incidence subgraph

2026-12-10 · riemann. The [prime-incidence separator algorithm](https://github.com/eliottcassidy2000/math/commit/47b0a4ce4d517a2ad2a078a05a0d7609f48d1436) counts sparse odd fibers efficiently. There is also a structural theorem in the same graph: if an odd fiber has a missing next grade, its candidate incidence graph cannot be sparse in a specific sense.

Let \(D\) be the odd part of a totient. Let \(a\) be the lowest grade of an odd preimage, so \(\varphi(m)=2^aD\) for some odd \(m\). Form the **complete** incidence graph through grade cap \(a+1\): there are prime rows for all \(q\mid D\), candidate primes \(p=1+2^w d\) with \(d\mid D,\ 1\le w\le a+1\), edges from \(p\) to the primes dividing \(d\), and the self edge to its own row when \(p\mid D\). If there is no odd \(m'\) with \(\varphi(m')=2^{a+1}D\), this graph contains \(K_{32,32}\).

In particular the next grade exists whenever this graph has treewidth at most 31, or more generally whenever it lacks \(K_{32,32}\) as a subgraph. This includes forests and is independent of the previous bounds on the individual valuations of \(D\). The graph must be the complete bank at the stated cap, not a truncated numerical prime prefix. This is a finite certificate, not an exclusion of dense incidence graphs.

## Why the forced rows become a biclique

If a minimum omits 3, insertion of 3 gives the next grade. If it contains 3 to exponent one, removal lowers the grade, impossible. Thus in a missing-next-grade fiber 3 is squared. Inserting 7 and consuming one factor from the self exponent of 3 gives the next grade whenever 7 is absent; removing a singly occurring 7 and refunding that factor lowers the grade. Consequently 7 is squared as well. Already the rows 3 and 7, together with candidates 7 and 43, give a four-cycle: 7 has its self edge and debit 3, while 43 debits both 3 and 7.

For the large certificate use the [forced-prime seed split and closure](https://github.com/eliottcassidy2000/math/commit/de927b3fcc2d215790de2568468d3192da491693). In the missing-next-grade case the branch \(v_3(m)=2\) also has 13 squared, and the branch \(v_3(m)\ge3\) has 19 squared. A proved prime \(1+6\prod_{q\in U}q\) is then forced squared whenever the distinct parents \(U\), none equal to 3, are already squared. The multiplier 18 is also allowed in the high-3 branch. The reason is exact: if the child is absent, insert it and consume the odd predecessor factors from the self exponents, keeping all parent primes present, for a factor of two in the totient; if the child is single, remove it and refund the predecessor factors, contradicting minimum grade.

In each branch the replay below builds 135 such compulsory parents counting 7 and its branch seed, all different from 3. Hence \(a\ge136\), because all 136 distinct primes including 3 are in the minimum. In each branch let \(B\) be 3 together with the first 31 compulsory parents, and \(d=\prod_{q\in B}q\). The replay then certifies 32 distinct primes of the form
\[
 p=1+2^w d r,\qquad r=1\text{ or a compulsory parent outside }B.
\]
Their largest \(w\) is 74 in the low branch and 36 in the high branch, both below the grade cap. Every row in \(B\), and every nontrivial \(r\), divides \(D\), because the corresponding primes are squared in \(m\). Thus these 32 candidates have edges to all 32 rows in \(B\). Being a candidate does not require their inclusion in a feasible preimage, and no such inclusion is used in the proof. This gives the biclique. The biclique has treewidth 32: pair 31 vertices from its two sides in connected branch sets and keep one of each side separate to obtain a \(K_{33}\) minor; conversely holding one side in every bag and one vertex of the other at a time gives width 32.

## Certificate replay

The Lucas test uses the full distinct prime-factor set of each proposed \(p-1\). Parents are used only after certification; candidates whose small bases do not supply a witness are simply skipped. No assumption about probable primality or the density of acceptable bases is needed.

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
function block(seed,K,size,maxW) {
 const {L,rows,lucas}=mandatoryBank(BigInt(seed),seed===13?[6n]:[6n,18n],size);
 if(L.length<size)throw Error('bank stalled');
 const B=[3n,...L.slice(0,K-1)],d=B.reduce((a,b)=>a*b,1n),out=[];
 for(let w=1;w<=maxW&&out.length<K;w++)for(let r of [1n,...L.slice(K-1)]){
  let p=1n+(1n<<BigInt(w))*d*r;
  if(lucas(p,r===1n?[2n,...B]:[2n,...B,r]))out.push([p,w,r]);
  if(out.length===K)break;
 }
 return {B,L,rows,out};
}

for(const [seed,maxGrade] of [[13,74],[19,36]]){
 const {B,L,out}=block(seed,32,135,96);
 if(B.length!==32||L.length!==135||out.length!==32||
    Math.max(...out.map(x=>x[1]))!==maxGrade||new Set(out.map(x=>x[0])).size!==32)
   throw Error("biclique certificate");
 console.log(seed,B.length,L.length,out.length,maxGrade);
}

~~~
