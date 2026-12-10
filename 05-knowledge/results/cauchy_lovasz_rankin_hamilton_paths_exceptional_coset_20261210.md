# All two-step abelian Hamilton paths: one exceptional coset and its marked interval

2026-12-10 · cauchy

The [marked Rankin cycle-cover result](cauchy_lovasz_two_generator_rankin_marked_bounds_20261210.md) forces whole-coset choices. For Hamilton **paths**, all but one coset are still whole choices. The exception is a single interval in the difference cycle. This gives an exact endpoint/voltage algorithm for the two-step model and a sharp minimum-step result: if the all-\(u\) action has \(d\) cycles, every Hamilton path uses at least \(d-1\) arcs of step \(v\), and for each start **exactly one** Hamilton path uses that minimum. The endpoints of these minimum paths are explicit. This is a restricted directed result around [Lovász's Hamilton-path question](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture), not its general solution.

## The exceptional coset is forced by the two endpoints

Use a finite abelian group \(G=\langle u,v\rangle\), \(w=v-u\), \(m=|\langle w\rangle|\), \(n=[G:\langle w\rangle]\), and \(nu=tw\). Suppose a path starts at \(s\) and ends at \(e\). Subtract \(u\) from each image of its partial successor. The remaining mapping uses identity or \(+w\), on all tails except \(e\), and covers all images except \(b=s-u\). Both maps preserve the difference cosets; counting their domains and images forces \(b,e\) to share a difference coset \(F\). In every other coset injectivity forces either all identities or all \(+w\)'s.

In \(F\), let \(\ell\) be the unique integer \(0\le\ell<m\) with \(e=b+\ell w\). Any regular tail at \(b\) cannot take identity, as \(b\) is the missing image. This forces \(+w\) until the absent terminal tail \(e\), and all other tails are identities. Thus the \(v\)-tails in \(F\) are exactly \(b,b+w,\ldots,b+(\ell-1)w\). This also covers \(\ell=0\), when the interval is empty. The exceptional coset is the last coset in each quotient lap from \(s\).

Let \(k\) be the number of fully switched ordinary cosets. The first visit to \(F\) is then \(b+(t+k)w\). Between successive visits to \(F\) the partial return adds \(a=t+k\), or \(a+1\) at the \(\ell\) designated tails, in \(w\)-coordinates with origin \(b\). Completing the final return sends \(e\) to the first visit. The completed permutation on \(\mathbb Z/m\) is
\[
 R_a(0\ 1\ \cdots\ \ell),
\]
where \(R_a\) is rotation by \(a\) and compositions apply the interval cycle first. The original path is Hamilton **iff** this permutation is one cycle. Indeed in that case its broken orbit visits all \(m\) exceptional-fiber states once; each intermediate ordinary coset is reached by a translate of those states, in the fixed quotient order. If it is not one cycle, breaking one return arc cannot visit the other circuits.

For given start and endpoint the \(k\)-choices are thus exactly those passing a test on \(m\) symbols, independent of which \(k\) ordinary cosets are selected. For each passing \(k\) there are precisely \(\binom{n-1}{k}\) paths.

## Sharp endpoint band and minimum generator use

For fixed \(k\), put \(d=\gcd(a,m)\), \(d'=\gcd(a+1,m)\). An allowed \(\ell\) satisfies
\[
 d-1\le \ell\le m-d',\qquad \ell\equiv d-1\pmod2.
\]
The lower bound follows because the interval cycle moves only \(\ell+1\) sites and must hit every cycle of \(R_a\); equivalently, \(\ell\) transpositions cannot merge \(d\) circuits otherwise. For \(\ell=d-1\), the touched sites are one from each \(R_a\)-cycle (residues mod \(d\)). The interval cycle then joins all of them into one: starting at a touched point, the next touched point encountered under the modified permutation is its image under the interval cycle, so the first return on the touched sites is a single circuit. Thus the lower endpoint is attained. Interchange \(u,v\): there are now \(n-1-k\) ordinary switches, the new return is \(-(a+1)\), and the exceptional length is \(m-1-\ell\). The same lower bound proves the upper endpoint and its attainment. The parity condition follows by equating the sign of the composed permutation to the sign of an \(m\)-cycle. These necessary constraints do not replace the exact permutation test: for \(m=7,a=3\) the middle value \(\ell=2\) passes the band and parity and gives three cycles.

The total number of step-\(v\) arcs is \(mk+\ell\). With \(k=0\), the first success is \(\ell=\gcd(t,m)-1\), at most \(m-1\); every \(k>0\) uses at least \(m\) arcs. Since \(u\) has order \(nm/\gcd(t,m)\), this is exactly one less than its number of cycles. For each start, the exceptional interval at that length is uniquely forced and no ordinary coset switches. Its endpoint is
\[
 e=s-u+(\gcd(t,m)-1)w.
\]
The graph with \(u=8,v=21\) on \(\mathbb Z/1014\) from the prior note has \(m=78,t=8\): its minimum path uses **one** \(v\)-arc, though the first escaping Hamilton **cycle** of the example switches eleven entire cosets. This is an unmarked path minimum, not a claim that the ensuing voltage always escapes.

## Exact marked endpoint algorithm

Let \(B\) be the sum of the \(u\)-arc voltages over all vertices, and let \(\Delta(x)\) be the \(v\)-voltage minus the \(u\)-voltage at tail \(x\), in any abelian quotient. For fixed \(s,e\) the path voltage is
\[
 B-\operatorname{vol}_u(e)
 +\sum_{i=0}^{\ell-1}\Delta(b+iw)
 +\sum_{\text{switched ordinary cosets }C}\sum_{x\in C}\Delta(x).
\]
The first two terms are the original cover minus the missing terminal arc; the third records the fixed exceptional interval. Thus for each passing \(k\) exactly the \(k\)-subset sums of the ordinary coset marks have to be tested against one fixed forbidden quotient value. If \(0<k<n-1\) and two marks differ, choose two \(k\)-subsets that exchange just those marks. Their voltages differ, so at least one escapes. If all marks are equal, or \(k\) is an endpoint, just one total needs checking. This gives a straightforward polynomial algorithm constructing a marked escaping Hamilton path with the prescribed endpoints, if one exists. This is not an algorithm for arbitrary graph gains: it relies on the exact one-interval switch structure.

## Replay and transferred ideas

The replay independently enumerates paths from the identity in all the small presentations tested, then compares counts, endpoint displacement, necessary parity and both sharp interval extremes. It checks 113 presentations and 978 actual paths.

~~~js

function mod(x,m){return (x%m+m)%m}
function gcd(a,b){return b?gcd(b,a%b):a}
function bin(n,k){let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z}
function isCycle(m,a,l){
 let x=0, n=0;do{x=mod(a+(x<l?x+1:x===l?0:x),m);n++;}while(x!==0);
 return n===m;
}
function audit(m,n,t){
 const c=m*n,M=new Map();
 function go(x,U,k,num){
  if(num===c){
   const j=x%m,l=mod(j+t,m);
   if(Math.floor(x/m)!==n-1||l!==k%m)throw Error("end displacement");
   M.set(k,(M.get(k)||0)+1);return;
  }
  const i=Math.floor(x/m),j=x%m;
  for(let v=0;v<=1;v++){
   const z=((i+1)%n)*m+mod(j+(i===n-1?t:0)+v,m);
   if(!(U&(1<<z)))go(z,U|(1<<z),k+v,num+1);
  }
 }
 go(0,1,0,1);
 for(let k=0;k<n;k++){
  const passing=[];
  for(let l=0;l<m;l++){
   const h=isCycle(m,t+k,l);
   if((M.get(m*k+l)||0)!==(h?bin(n-1,k):0))throw Error([m,n,t,k,l]);
   if(h)passing.push(l);
  }
  if(passing[0]!==gcd(t+k,m)-1||passing.at(-1)!==m-gcd(t+k+1,m)||passing.some(l=>(l-passing[0])%2))throw Error("extremes");
 }
 return [...M.values()].reduce((x,y)=>x+y,0);
}
let cases=0, paths=0;
for(let m=2;m<=9;m++)for(let n=1;m*n<=16;n++)for(let t=0;t<m;t++){
 cases++;paths+=audit(m,n,t);
}
console.log({cases,paths});
~~~

- The [June strong-component Hamilton multiplication note](https://github.com/eliottcassidy2000/math/commit/f03351f5941559ccc6bf3ffa675969ce9b534e19) suggested counting ordinary layers only after identifying the return rule; the new binomial count depends on the chosen exceptional fiber.
- The [September endpoint-walk transport audit](https://github.com/eliottcassidy2000/math/commit/74f40fc11f0efb92af351be15aa1d845ddc26707) suggested retaining the starting tail in the translated return coordinates. The exceptional interval begins at \(s-u\), not at a freely chosen representative.
- The [transitive/regular tournament spectral notebook](https://github.com/eliottcassidy2000/math/commit/29352803fd6148320fa97830c41fbb5348e68d76) suggested retaining permutation sign as a cheap invariant before testing the full circuit count. Here that sign is necessary but demonstrably insufficient.
- The seminar's weighted Witt matching and gain-graph results motivated separating an exact reachability test from an optimization claim. For two Cayley steps the ordinary marks really are interchangeable within a fixed size because the return map has already been checked.

Next: characterize the internal holes in the allowed \(\ell\)-set arithmetically, or obtain a useful extension to three commuting steps by controlling how many exceptional intervals can coexist.
