# The eleventh bit eliminates the rival Mondrian parity profile

For the fixed labeled 24-piece Mondrian diagram, with normalized boundary 16128×6600 and common area 4435200, the other odd-width support {8,9,11,13} lifts modulo 1024 but **does not lift modulo 2048**. This is the smallest power of two that removes it. The published parity profile is therefore forced before imposing positive lengths. The published valuation word has exactly **2^83** coordinate assignments mod 2048, with the lower terminals fixed at zero. These are local coordinate assignments, not new tilings.

We use [the two-profile mod-512 sieve](https://github.com/eliottcassidy2000/math/blob/a476baca43f1818e106ae50a7506946ad6cd4d89/research/mondrian-24-first-dyadic-parity-obstruction-mod512.md) and [the tenth-bit result](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md). For additional audit: at modulus 512 the two profiles have 441 and 157 full valuation words respectively (rival, published); exactly one word per profile reaches 1024, each with 2^80 solutions. The valuation DFS uses the source's consistency test but records *all* leaves instead of returning at the first. The script below begins from the two audited mod-1024 words and proves the next obstruction and count. The prior real positivity proof is separate.

## Two unit bits and a four-tile contradiction

On an oriented coordinate edge from u to v with prescribed valuation k, write a_j,b_j for the respective coordinate bits. The bits below k are equal, and a_k⊕b_k=1. The first bit above the low unit bit in (v−u)/2^k is
`B₁=a_(k+1)⊕b_(k+1)⊕a_k`.
The second bit above the low one is
`B₂=a_(k+2)⊕b_(k+2)⊕a_(k+1)(1⊕b_(k+1))⊕(1⊕a_(k+1)⊕b_(k+1))a_k`.
Indeed the borrow entering k+1 is a_k; the borrow entering k+2 is one when the tail bit exceeds the head bit, or when the bits are equal and there was an incoming borrow. This keeps sign rather than using absolute differences.

The unit area is 17325≡5 mod 8. Modulo 4 in the units, both first extra bits must agree. This is linear. With that agreement their mod-8 product is 5 precisely when the two second extra bits disagree: (1+2b+4c)(1+2b+4d) ≡ 1+4(c+d) mod 8. Consequently every tile imposes one quadratic Boolean equation, B₂(width)⊕B₂(height)=1, on the affine solution space of the tenth bit. For the rival, XOR the equations for **tiles 14,17,18,22** after eliminating the tenth-bit linear equations. All variable monomials cancel and the left-minus-right sum is **1**. This supplies a short contradiction rather than testing all 2^80 lower assignments.

For the published word the four corresponding dependency relations have zero right side. For the full system after eliminating the earlier bits, there are 103 free variables. Only 16 occur in any quadratic monomial. Linear-only columns have rank 14, leaving 10 residual equations on the 16 variables; the effective residual polynomial vector has just nine nonzero monomials. There are 1,024 assignments passing those equations, and each has 2^(103−16−14) extensions, giving 2^83.

## Exact replay of the two eleventh-bit systems

The entries below are ordered contact-level indices, and tile indexing is one-based. Boolean polynomial masks label the constant at 0, linear terms at indices 1..n, and each unordered distinct-variable product by a separate triangular index.
~~~js
const G=[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]]];
const word=[[8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8],[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8]];
function equations(w){
 let n=0;
 const maps=[14,13].map((s,j)=>Array.from({length:s},(_,v)=>
  Array.from({length:11},(_,b)=>v===0?0n:v===s-1?BigInt(([16128,6600][j]>>b)&1):1n<<BigInt(++n))));
 const base=new Map;
 function insert(x){
  while(x>1n){const j=x.toString(2).length-1;
   if(!base.has(j)){base.set(j,x);return;}
   x^=base.get(j);
  }
  if(x)throw Error("mod-1024 inconsistency");
 }
 function normal(x){
  for(let i=n;i>=1;i--)if(base.has(i)&&((x>>BigInt(i))&1n))x^=base.get(i);
  return x;
 }
 const f=w.map((k,e)=>{
  let q=0n,terms=[];
  for(let s=0;s<2;s++){
   const [u,v]=G[s][e],[a,b]=[maps[s][u],maps[s][v]],d=s===0?k:8-k;
   for(let j=0;j<=d;j++)insert(a[j]^b[j]^BigInt(j===d));
   q^=a[d+1]^b[d+1]^a[d];terms.push([a[d+2]^b[d+2],a[d+1],b[d+1],a[d]]);
  }
  insert(q);return terms;
 });
 const bit=(x,i)=>Boolean(x>>BigInt(i)&1n);
 const support=x=>Array.from({length:n+1},(_,i)=>i).filter(i=>bit(x,i));
 const mon=(i,j)=>{if(i<j)[i,j]=[j,i];return !j||i===j?i:n+1+i*(i-1)/2+j-1;};
 function mul(a,b){
  let x=0n;for(const i of support(a))for(const j of support(b))x^=1n<<BigInt(mon(i,j));return x;
 }
 const pol=f.map(t=>t.reduce((P,values)=>{
  const [d,a,b,z]=values.map(normal);return P^d^mul(a,1n^b)^mul(1n^a^b,z);
 },1n));
 return {n,base,mon,pol,bit};
}
const rv=equations(word[0]);
if([14,17,18,22].reduce((s,t)=>s^rv.pol[t-1],0n)!==1n)throw Error("rival");
const {n,base,mon,pol,bit}=equations(word[1]);
const raw=e=>pol.reduce((r,w,j)=>r|(Number(bit(w,e))<<j),0);
const active=new Set;
for(let i=1;i<=n;i++)for(let j=1;j<i;j++)if(raw(mon(i,j))){active.add(i);active.add(j);}
const lo=new Map;
for(let i=1;i<=n;i++)if(!active.has(i)){
 let v=raw(i);while(v){const p=31-Math.clz32(v);if(!lo.has(p)){lo.set(p,v);break;}v^=lo.get(p);}
}
function col(e){let v=raw(e);for(let j=23;j>=0;j--)if((v>>j&1)&&lo.has(j))v^=lo.get(j);return v;}
const a=[...active],terms=[[0,col(0)]];
for(let i=0;i<a.length;i++){terms.push([1<<i,col(a[i])]);for(let j=0;j<i;j++)terms.push([(1<<i)|(1<<j),col(mon(a[i],a[j]))]);}
let count=0;
for(let x=0;x<(1<<a.length);x++){
 let r=0;for(const [m,c] of terms)if((x&m)===m)r^=c;if(!r)count++;
}
if(n-base.size!==103||active.size!==16||lo.size!==14||count!==1024||
 (BigInt(count)<<BigInt(n-base.size-active.size-lo.size))!==(1n<<83n))throw Error("lift count");
~~~
