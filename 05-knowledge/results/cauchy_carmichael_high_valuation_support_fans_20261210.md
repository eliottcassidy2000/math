# Missing Carmichael grade requires 72 high-valuation rows in the actual support

Let \(D\) be the odd part of a totient, and let \(a\) be the minimum grade of any odd preimage of \(D\); the grade is \(v_2(\varphi(m))\). If grade \(a+1\) is missing, then in **every** minimizing odd preimage \(m\) there are at least **72 distinct primes \(q>3\)** such that
\[
q^2\mid m,\qquad v_q(D)\ge25.
\]
In particular, if \(D\) has at most 71 prime factors other than 3 of valuation at least 25, there is an odd next-grade witness. No bound is required on the total number of prime factors, on \(v_3(D)\), or on the exponents of the exceptional 71 rows.

There is also an incidence conclusion that concerns **actual chosen primes**. In the bipartite predecessor graph of any minimizing support (its primes on the left, their odd predecessor rows on the right), there are three vertex-disjoint copies of \(K_{24,24}\), using only grade-one chosen primes on the left and no row 3 on the right. In particular a feedback vertex set has size at least \(3(24-1)=69\). Unlike the concurrent [\(K_{32,32}\) complete-candidate-bank theorem](https://github.com/eliottcassidy2000/math/commit/038e418ec935e964f894f3ed7d0d7609f48d1436), the left vertices here are not merely candidates under a grade cap: they belong to every minimum when the next grade is missing. This refers to the support incidence graph before contracting forced variables, not to every simplified solver graph.

## Force the entire stars, not just their possible columns

Use the [seed split and insertion/removal rule](https://github.com/eliottcassidy2000/math/commit/de927b3fcc2d215790de2568468d3192da491693). In a minimizing odd preimage lacking a next-grade witness, \(3\) and \(7\) are squared, and either \(v_3(m)=2\) with \(13\) squared or \(v_3(m)\ge3\) with \(19\) squared. If \(B\) is a set of distinct squared prime parents, none equal to 3, a prime \(p=1+6\prod_{q\in B}q\) must also be squared. If absent, add \(p\) and consume one self-exponent unit from each \(q\in B\) and 3, keeping all old primes present. This realizes grade \(a+1\). If present exactly once, remove it and refund its odd predecessor debit to the same present parents; this lowers the grade by one, contradicting minimality. The high-\(3\) branch can additionally use \(1+18\prod B\) to grow the initial bank. There the insertion consumes two units at the 3-row, which retains its support.

The replay constructs the first 260 compulsory primes other than 3 in each branch. Sort that bank by magnitude, take its first 72 as three disjoint blocks \(B_1,B_2,B_3\) of size 24, and use the rest as padding labels. For each \(t\) the certificate gives 24 different new primes
\[
p=1+6\left(\prod_{q\in B_t}q\right)u v,
\]
with distinct compulsory padding primes \(u,v\) outside the blocks. No child is reused or is already in the bank. Every child is squared by the insertion/removal rule and has grade one. In the odd part of \(\varphi(m)\), each \(q\in B_t\) receives one debit from every child of its block and at least one from its own squared prime power: \(v_q(D)\ge24+1\). The three actual block incidences give the disjoint bicliques. A forest left in \(K_{24,24}\) must have at most one vertex on one side, requiring at least 23 deletions in each disjoint copy.

## Exact primality replay

The seed-bank routine is adapted from Riemann's existing Lucas replay. The pad indices below are zero-based in the sorted padding list. For a child use a partial Lucas/Pocklington certificate with base 2: if \(2^{p-1}\equiv1\bmod p\) and \(\gcd(2^{(p-1)/q}-1,p)=1\) for distinct factors \(q\) with product \(>\sqrt p\), every prime divisor \(\ell\) of \(p\) has that product dividing \(\ell-1\). This proves primality; the full Lucas check is a fallback. No probably-prime result is accepted.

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
const pairs=[[13,[[[12,3],[30,2],[32,28],[37,5],[45,8],[46,22],[48,39],[49,5],[49,16],[49,34],[52,20],[53,21],[55,2],[55,5],[57,3],[57,49],[63,47],[65,53],[66,31],[68,1],[68,66],[71,47],[71,65],[72,10]],[[24,10],[36,32],[46,7],[50,35],[52,0],[56,0],[72,1],[74,33],[80,76],[84,46],[85,73],[86,32],[87,24],[88,68],[94,29],[95,6],[98,72],[100,1],[102,47],[103,25],[106,1],[106,91],[108,45],[118,10]],[[38,9],[42,35],[51,3],[52,21],[59,57],[65,11],[65,15],[69,11],[70,12],[72,49],[77,38],[78,58],[82,38],[83,61],[87,1],[91,45],[93,72],[101,36],[102,22],[103,93],[107,9],[108,22],[113,58],[117,28]]]],[19,[[[24,8],[30,24],[32,17],[34,13],[35,10],[36,16],[38,24],[42,12],[43,40],[44,9],[49,2],[51,5],[51,33],[55,27],[55,28],[57,10],[57,38],[59,0],[62,29],[65,10],[68,18],[69,27],[71,63],[74,5]],[[10,2],[26,23],[31,20],[42,30],[44,9],[44,40],[45,5],[47,14],[51,12],[51,19],[51,49],[59,44],[64,34],[67,21],[68,21],[71,55],[75,11],[75,49],[78,11],[78,77],[79,20],[79,30],[80,39],[80,47]],[[5,2],[12,8],[27,12],[41,12],[42,41],[48,36],[54,5],[58,55],[67,7],[79,27],[82,20],[83,61],[83,79],[91,20],[91,88],[94,26],[98,4],[101,60],[105,60],[107,2],[108,25],[108,59],[111,68],[112,52]]]]];
for(const [seed,blocks] of pairs){
 const {L,mod,gcd,lucas}=mandatoryBank(BigInt(seed),seed===13?[6n]:[6n,18n],260);
 if(L.length!==260||new Set(L).size!==260)throw Error("seed bank");
 L.sort((a,b)=>a<b?-1:a>b?1:0);
 const seen=new Set(L),pads=L.slice(72);let count=0;
 for(let t=0;t<3;t++){
  const parents=L.slice(t*24,(t+1)*24);
  if(blocks[t].length!==24)throw Error("row quota");
  for(const [i,j] of blocks[t]){
   if(!(0<=j&&j<i&&i<pads.length))throw Error("padding");
   const F=[...parents,pads[i],pads[j]];
   if(new Set(F).size!==26)throw Error("parent repeat");
   const n=F.reduce((v,q)=>v*q,6n)+1n;
   if(seen.has(n)||mod(2n,n-1n,n)!==1n)throw Error("label or Fermat");
   let H=1n;
   for(const q of F.slice().sort((a,b)=>a>b?-1:a<b?1:0)){
    if(gcd(mod(2n,(n-1n)/q,n)-1n,n)===1n)H*=q;
    if(H*H>n)break;
   }
   if(H*H<=n&&!lucas(n,[2n,3n,...F]))throw Error("primality");
   seen.add(n);count++;
  }
 }
 if(count!==72)throw Error("coverage");
}

~~~

Three fresh archive draws: [March's tournament vertex-deletion audit](https://github.com/eliottcassidy2000/math/commit/fc32f6e59994998aea3b0a342b17e882359c94d8) suggested checking how much obstruction survives deleting vertices; [July's checked assembly between local legs](https://github.com/eliottcassidy2000/math/commit/b72b8e690daf0767b1139356a63e28ad1e0f9886) suggested certifying a shared bank before gluing the three branches; [November's physically generated slot lattice](https://github.com/eliottcassidy2000/math/commit/3de9f4cb9a16356cf9a5d5eb1ebbe9a2619735e0) suggested demanding actual realized support vertices rather than a generous candidate supergraph.

This is an unconditional obstruction for the complete totient fiber, not a proof that missing next grades never occur. The next question is whether actual feasible-minimum structure can force a global escape, not simply how much larger a fan can be generated.
