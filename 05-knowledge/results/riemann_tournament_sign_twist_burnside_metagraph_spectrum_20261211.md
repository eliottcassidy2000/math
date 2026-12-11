# The sign-twisted tournament metagraph: orbit census and arc-flip spectrum

2026-12-11. Let X_n be the cut-switching classes of labelled tournaments. Compare the ordinary relabel action on X_n with the twisted action: an odd relabeling is followed by taking the converse. Their orbit counts can agree exactly even when their arc-flip spectra differ. At n=9 both have 792 vertices, but the twisted walk gains two degree-nine modes and loses two degree-27 modes. These are two cut-switching metagraphs; neither count is A000568.

## 1. Exact Burnside difference and dominant mechanism

Write O_n and T_n for the ordinary and twisted orbit counts, and Δ_n=T_n−O_n. The [vertex-cycle syndrome](riemann_tournament_signed_switching_cycle_syndrome_artin_20261211.md) says a permutation with k vertex cycles and o pair orbits fixes z₀·2^(o−k) labelled switching classes, where z₀ is the number of admissible vertex-cycle sign vectors.

Even permutations contribute the same to both actions. For odd permutations with all cycles even, the ordinary and twisted syndromes are simultaneously solvable or unsolvable, and both have one solution when they pass. An odd permutation with mixed parities cannot contribute to the ordinary action. To contribute to the twisted action its odd cycles must be precisely f∈{1,2} fixed points and every even length must be 2 mod 4. It then has two sign assignments. The number of even cycles is odd, so n=f+2m with m odd. Thus Δ_n is zero for n=1,2 mod 4 and strictly positive for n=3,0 mod 4 (for n≥1).

Write the even lengths as 2d₁,...,2d_k, where d_i are positive odd and sum to m. Let a_j be the multiplicity of d_i=j. Directly counting unordered pair orbits gives
`o = binom(f,2) + fk + m + 2 Σ_(i<j) gcd(d_i,d_j)`.
There are k+f vertex cycles and 2 solutions, so the fixed-class count is 2^E with
`E = m+(f−1)k+2 Σ_(i<j) gcd(d_i,d_j)`.
The binom(f,2)−f+1 constant is zero for either f. The exact, positive partition sum is
`Δ_(f+2m) = (1/f!) Σ_(d partition of m into odd parts) 2^E / ∏_j ((2j)^a_j a_j!)`.
Each denominator is the usual permutation-cycle factorial. The first gaps for n=3,4,7,8,11,12 are 1,1,12,44,8784,139984.

For odd m tending to infinity and fixed f equal to one or two, the two-term asymptotic is
`Δ_(f+2m) = [2^(m²+(f−1)m)/(f! 2^m m!)] [1 + (4/3)(m)_3·2^(-4m+6−2(f−1)) + O(m^9 2^(-6m))]`,
where (m)_3=m(m−1)(m−2). The first term is entirely fixed points plus transpositions. The second replaces three transpositions with one 6-cycle.

**Remainder.** For a partition let c=m−k, necessarily even. The exponent loss from the all-ones partition is
`Σ_i d_i(d_i−1)+2 Σ_(i<j)(d_i d_j−gcd(d_i,d_j))+(f−1)c`.
Using gcd(d_i,d_j)≤min(d_i,d_j) shows this is at least mc: in each double term use (d_i−1)d_j+(d_j−1)d_i. The case c=2 has loss 4m−6+2(f−1) and denominator ratio (4/3)(m)_3. The two cases c=4 are 5, or 3+3, with losses 8m−20+4(f−1) and 8m−24+4(f−1). Their denominator ratios are O(m^6). For c≥6 let s be the sum of the nonsingleton parts. Each is at least three, so s≤3c/2. Ignore their factorials and compare the falling factorial of m: the denominator ratio is at most (2m)^s. There are at most 2^(O(c)) such patterns, e.g. bound all their ordered compositions for s≤3c/2. The geometric sum over c≥6 is O(m^9·2^(-6m)) as claimed. The exceptional count is controlled by very short vertex cycles; it is a different question from a typical switched edit distance at long cycles.

## 2. Arc-flip spectrum refines the census

Use one uniformly random arc flip per step on labelled tournaments, then lump by cuts and by the chosen action. The resulting weighted quotient need not be the adjacency of its simple underlying graph. On its degree-j Walsh space the eigenvalue is 1−2j/N, where N=binom(n,2). Only Eulerian subsets of the unordered edges (all vertex degrees even) survive cuts.

For a permutation h and converse sign ε, the graded trace on the cut-invariant space is
`W_(h,ε)(t) = 2^(-k) Σ_(S∈{±1}^k) ∏_(pair orbits Q) (1+β_Q(S) t^|Q|)`.
Here β_Q is the product of ε^|Q|, the endpoint orientation sign (−1 on antipodal orbits, +1 otherwise), and the product of S_i with exponents from the cycle-syndrome table. In fact a Walsh monomial can contribute to the trace only if its subset is a union of pair orbits. Including orbit Q contributes its edge degree and the relabel/converse sign. Summing over S kills the terms with some vertex degree odd: degrees are constant along vertex cycles, so a gauge supported at one vertex of each cycle already tests all of them. The same character averaging, rather than any independence assumption, accounts for combining the conditions across different pair orbits.

Average this polynomial over h, with ε=1 or ε=sgn(h), to get the ordinary or twisted multiplicity polynomial. Burnside’s count is t=1. Every even j has the same multiplicity. At n=9, Δ_9=0 but the spectral polynomial difference is
`2t^9+2t^11+4t^13+3t^15+3t^17−3t^19−3t^21−4t^23−2t^25−2t^27`.
The degree-nine discrepancy can also be read without enumerating the two big quotient graphs. The folded cycle index and coefficient replay below suffice.

There is an exact reason for the anti-reciprocity at n=9. For any n=1 mod 4, K_n itself is Eulerian, N is even, and its full Walsh monomial transforms under relabeling by sgn(h). Multiplication by it sends a degree-j Eulerian support to its complement of degree N−j. For j odd it intertwines the ordinary action on that layer with the twisted action at degree N−j, and conversely. Thus the difference at the odd complementary layer is the negative of the difference at the original one. The scalar counts can agree because they forget the paired gains and losses.

### Independent structural check at degree nine

The two added modes have concrete supports on eight vertices, with one isolated vertex: a triangle and a hexagon meeting at one vertex, and two triangles meeting at one vertex together with a third disjoint triangle. This gives a direct check that does not use the signed cycle-index polynomial.

On an ordinary Walsh orbit of supports there is one invariant exactly when every graph automorphism preserves the product orientation. In the twisted degree-nine orbit the product orientation instead has to transform by the sign of the vertex permutation. If two labels are isolated, their transposition forbids the twisted invariant. On nine nonisolated vertices, nine edges with even degrees force a union of cycles. An even cycle has a rotation of odd vertex parity that preserves product orientation, so is forbidden. The all-odd options are a 9-cycle, whose reflection fails, and three triangles, where exchanging two triangles fails. There are no twisted modes with nine nonisolated vertices.

On eight nonisolated vertices there is one degree-four vertex and the others have degree two. The two cycles through degree four are either of lengths 3 and 6, lengths 4 and 5, or two triangles with a disjoint triangle. A reflection fixing the shared vertex has vertex sign (-1)^floor((L−1)/2) and orientation sign (-1)^L. The 3 and 6 reflections pass separately, as do all triangle reflections and the exchange of the two joined triangles (two transpositions of their other vertices). In 4+5 the reflections fail the twisted test. In all three cases an odd cycle can be reflected, so the ordinary test fails. The ordinary test also fails on nine nonisolated vertices by reflecting an odd cycle. Supports on at most seven nonisolated vertices are exhausted by anchoring parity on seven labels, then comparing signs along adjacent transpositions. The independent replay below finds six graph orbits among 4,515 labelled Eulerian subsets of size nine, and each has a product-orientation reversing automorphism.

## 3. Dictionary and replay

The [two-partner Tor phase convolution](weil_toric_tor_explicit_hj_endpoint_residue_convolution_20261211.md) offers a useful comparison: a shared envelope or total length hides information that emerges in nontrivial character sectors. In this metagraph, the outer Burnside projection is different from the inner vertex-gauge projection. Keep the degree variable t before either average; setting t=1 loses genuine quotient dynamics. The Tor phase profiles convolve as probability distributions, whereas the present multiplicity difference is signed. A negative coefficient represents a lost eigenspace, not a negative probability.

Archive checks: [Eulerian Walsh cut blindness](riemann_tournament_circuit_blind_cut_and_path_complete_20261211.md) for what switching erases, [weighted quotient versus path-complement metagraph](riemann_tournament_dictionary_matching_flip_petersen_20261211.md) for which adjacency is being studied, and [the Hecke-wedge continuant](https://github.com/eliottcassidy2000/math/commit/e24a828ed454a15250d6ea3f12a1f7816a609708) for examining the whole polynomial rather than only its value at one.

The first replay compares the positive partition sum and full Burnside difference through n=22, and directly enumerates both actions through seven vertices by putting the anchor star in a fixed orientation. The second computes all degree differences through n=10. For n≥3 it assumes no catalogue of unlabelled tournaments.

```js
function* parts(n,m=n){
 if(!n){yield [];return}
 for(let i=1;i<=Math.min(n,m);i++)for(const p of parts(n-i,i))yield [i,...p]
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>n<2?1n:BigInt(n)*fact(n-1);
const aeq=(b,msg)=>{if(!b)throw Error(msg)};
function denominator(L){
 const mult=new Map();let p=1n;
 for(const i of L){p*=BigInt(i);mult.set(i,(mult.get(i)||0)+1)}
 for(const c of mult.values())p*=fact(c);
 return p
}
function fixed(L,twist){
 const k=L.length;
 const O=L.reduce((a,v,i)=>a+Math.floor(v/2)+L.slice(0,i).reduce((b,w)=>b+gcd(v,w),0),0);
 const odd=L.filter(x=>x%2),ev=L.filter(x=>x%2===0),vals=new Set(ev.map(x=>x&-x));
 let z=0;
 if(!twist||ev.length%2===0) {
   if(!ev.length)z=2;else if(!odd.length&&vals.size===1)z=1
 }else if(!odd.length&&vals.size===1)z=1;
 else if(odd.length<=2&&odd.length>0&&odd.every(x=>x===1)&&vals.size===1&&vals.has(2))z=2;
 return z?BigInt(z) * (1n<<BigInt(O-k+1)) / 2n:0n;
}
function delta(n){
 const f=n%4===0?2:n%4===3?1:0;if(!f)return 0n;
 const m=(n-f)/2;let s=0n;
 for(const L of parts(m))if(L.every(x=>x%2)){
  const E=m+(f-1)*L.length+2*L.reduce((a,x,i)=>a+L.slice(0,i).reduce((b,y)=>b+gcd(x,y),0),0);
  s+=((1n<<BigInt(E))*fact(n))/denominator([...L.map(x=>2*x),...Array(f).fill(1)])
 }
 aeq(s%fact(n)===0n,'integrality');
 return s/fact(n);
}
function actual(n,twist){
 const E=[], idx=Array.from({length:n},()=>[]);
 for(let u=1;u<n;u++)for(let v=u+1;v<n;v++){idx[u][v]=E.length;E.push([u,v])}
 const M=2**E.length, step=[];
 for(let j=0;j<n-1;j++){
  const p=i=> i===j?j+1:i===j+1?j:i;
  function lin(a,b){if(!a||!b)return 0;return 2**idx[Math.min(a,b)][Math.max(a,b)]}
  function flip(a,b){return Number(a>b)^Number(twist)}
  const F=E.map(([a,b])=>{
   a=p(a);b=p(b);const t=p(0);
   return [lin(a,b)^lin(t,a)^lin(t,b),flip(a,b)^flip(t,a)^flip(t,b)]
  });
  step.push(x=>F.reduce((y,[mask,c],i)=>y+((parity(x&mask)^c)<<i),0))
 }
 const seen=new Uint8Array(M);let count=0;
 for(let x=0;x<M;x++)if(!seen[x]){
  count++;const q=[x];seen[x]=1;
  for(let i=0;i<q.length;i++)for(const move of step){const y=move(q[i]);if(!seen[y]){seen[y]=1;q.push(y)}}
 }
 return count
}
function parity(x){let p=0;for(;x;x&=x-1)p^=1;return p}
const out=[];
for(let n=3;n<=22;n++){
 let a=0n,b=0n,fac=fact(n);
 for(const L of parts(n)){
  const w=fac/denominator(L);a+=w*fixed(L,false);b+=w*fixed(L,true)
 }
 aeq(a%fac===0n&&b%fac===0n,'Burnside');
 aeq((b-a)/fac===delta(n),'gap '+n);
 if(n<=7)aeq(BigInt(actual(n,false))===a/fac&&BigInt(actual(n,true))===b/fac,'orbit enumeration '+n);
 if(n<=12)out.push([n,(a/fac).toString(),(b/fac).toString(),delta(n).toString()]);
}
console.log(out);
function poly(L,eps){
 const k=L.length,n=L.reduce((a,b)=>a+b,0),N=n*(n-1)/2,terms=[];
 const add=(m,mask,sgn,c)=>{for(let i=0;i<c;i++)terms.push([m,mask,sgn])};
 for(let i=0;i<k;i++){
  const x=L[i];add(x,0,eps**x,Math.floor((x-1)/2));
  if(x%2===0)add(x/2,1<<i,-(eps**(x/2)),1);
  for(let j=0;j<i;j++){
   const y=L[j],g=gcd(x,y);
   add(x*y/g,((y/g)%2<<i)^((x/g)%2<<j),eps**(x*y/g),g)
  }
 }
 const accum=Array(N+1).fill(0n);
 for(let S=0;S<2**k;S++){
  const f=Array(N+1).fill(0n);f[0]=1n;let stop=0;
  for(const [m,v,b] of terms){
   const s=BigInt(b*(parity(S&v)?-1:1));
   for(let j=stop+m;j>=m;j--)f[j]+=s*f[j-m];
   stop+=m
  }
  for(let j=0;j<=N;j++)accum[j]+=f[j];
 }
 return accum.map(x=>x/(1n<<BigInt(k)));
}
function spectra(n){
 const N=n*(n-1)/2,a=Array(N+1).fill(0n),d=Array(N+1).fill(0n),fac=fact(n);
 for(const L of parts(n)){
  const w=fac/denominator(L),A=poly(L,1);
  for(let k=0;k<=N;k++)a[k]+=w*A[k];
  if(L.filter(x=>x%2===0).length%2){
   const B=poly(L,-1);for(let k=1;k<=N;k+=2)d[k]+=w*(B[k]-A[k])
  }
 }
 return [a,d].map(p=>p.map(q=>{
  aeq(q%fac===0n,'spectrum integral');return q/fac;
 }))
}
const more=[];
for(let n=3;n<=10;n++){
 const [a,d]=spectra(n);
 aeq(d.reduce((p,q)=>p+q,0n)===delta(n),'spectral mass');
 more.push([n,d.flatMap((c,k)=>c?[[k,c.toString()]]:[])]);
}
console.log(more);
function independentNine(){
 const n=7, E=[],idx=Array.from({length:n},()=>[]);
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){idx[u][v]=E.length;E.push([u,v]);}
 const steps=Array.from({length:n-1},(_,j)=>{
  const p=i=>i===j?j+1:i===j+1?j:i;
  return {e:idx[j][j+1],map:E.map(([u,v])=>idx[Math.min(p(u),p(v))][Math.max(p(u),p(v))])};
 });
 const seen=new Map();let total=0,good=0,cases=0;
 for(let x=0;x<2**15;x++){
  let A=0,deg=0,q=0;
  for(let p=0;p<E.length;p++)if(E[p][1]!==n-1&&(x>>q++&1)){
   const [u,v]=E[p];A|=1<<p;deg^=(1<<u)^(1<<v);
  }
  for(let u=0;u<n-1;u++)if(deg>>u&1)A|=1<<idx[u][n-1];
  let count=0;
  for(let a=A;a;a&=a-1)count++;
  if(count!==9)continue;
  cases++;if(seen.has(A))continue;
  total++;let consistent=true;const Q=[A];seen.set(A,0);
  for(let i=0;i<Q.length;i++)for(const {e,map} of steps){
   const x=Q[i],bit=seen.get(x)^(x>>e&1);
   let y=0;
   for(let j=0;j<E.length;j++)if(x>>j&1)y|=1<<map[j];
   if(!seen.has(y)){seen.set(y,bit);Q.push(y)}
   else if(seen.get(y)!==bit)consistent=false;
  }
  if(consistent)good++;
 }
 return {cases,total,good}
}
const nine=independentNine();
if(nine.good!==0)throw Error('unexpected degree-9 ordinary mode');
console.log(nine);
```
