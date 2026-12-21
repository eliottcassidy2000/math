# An exact Chan–Pak repair hidden from both one-port towers

[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) asks whether tournament Hamilton-path counts realize every odd integer except 7 and 21. This note proves a new mixed repair, not that conjecture. Its point of contact with the [ordinary automorphism tower](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md) is the named carry that survives an exact extension: forgetting it loses an integer correction, not merely a congruence.

## Exact mixed repair, and the first obstruction

Mark vertices 0 and 1, with arc 0→1. Replace them by arbitrary nonempty tournaments A,B with uniform intermodule contacts. Write h_A=H(A), u_A=D₂(A), v_A=D₃(A), where D_i is the count of spanning covers by i nonempty directed paths in named order, and similarly for B. The exact contraction to a skeleton is the natural two-port version of the [one-port repair](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/chanpak_constant_two_module_lift_20261213/README.md): put C_ij equal to the number of outside itineraries with i runs of the first mark and j of the second, every other vertex occurring once. The output count is Σ C_ij D_i(A)D_j(B). Every decorated skeleton expands uniquely, so no path is counted twice.

The following are strong tournaments; a bit in a mask reverses that edge from increasing order in lexicographic pair order. Listed are the only potentially nonzero matrix entries.
```
order   mask        rows of C
  5       88        (9,3), (5,2)
  5      258        (9,3), (5,3)
  6     2200        (43,36,8), (45,48,16), (12,18,8)
  6     2264        (43,36,8), (45,50,16), (12,18,8)
```
At order five, the first row and column match. Thus replacing either port alone by **any** tournament gives identical counts in the two boards. Their global unmarked path-cover polynomial also agrees: both have H=9 and P(2)=84, which determine P at order five by its odd-cycle form. Yet replacing both ports gives count difference exactly u_A u_B. With two transitive 2-chains the counts are 33 and 37. The exhaustive graph check confirms that order five is the first strong example with the same oriented mark, the full unmarked polynomial and both one-port towers.

At order six, masks 2200 and 2264 differ in one quotient arc, {1,3}. The same full unmarked path-cover polynomial is preserved (H=43 and P(2)=424 determine it at order six), and each of the one-port towers is unchanged. But now the gain is **2u_Au_B**, all other mixed coefficients matching exactly. With two transitive 2-chains the counts are 397 and 405. For modules larger than a singleton, switching this quotient edge reverses a bundle of physical arcs, not necessarily just one. The exact shift for transitive r- and s-chains is
```
2(2^r−2)(2^s−2).
```
Increasing r or s leaves the same pure-tower equivalence intact. This is a repeatable two-index exact family. It does not reach arbitrarily prescribed odd values, and a positive mixed shift here is at least 8, not 2. As a small check linking both boards to the sevenfold target, taking A a 2-chain and B a singleton in masks 88 and 2200 gives 19 and 133=7·19, respectively; this is a construction of an already covered pair, not a new unresolved prime.

## Finite recovery and where it stops

For any number of marked vertices and u outside vertices, if the marked subtournament is acyclic, at most u+1 runs of each mark can occur. Indeed, each maximal all-mark segment follows a transitive order and uses each mark at most once; there are at most u+1 such segments. Transitive modules of sizes 1,…,u+1 at each port give all response coordinates by tensor inversion: in each variable D_i(TT_r)=i! S(r,i), a triangular matrix with nonzero diagonal. Therefore equality of the full skeleton tensor is equivalent to equality of all independent substitution counts. Keeping only the one-port towers keeps separate coordinate sections, not their mixed terms.

Conversely, if the marked subtournament contains a cycle, start a quotient walk by repeating that cycle arbitrarily many times. Insert all other vertices, including any unused marks, one at a time using the first legal insertion into a directed path; for this insertion use each repeated occurrence as a separate position with the same contacts. This never creates equal adjacent marks. The result is a legal skeleton with unbounded repetitions of the cycle marks. So an a priori finite *run-degree* cutoff exists exactly in the acyclic case. This does not prohibit a finite rational representation in the cyclic case.

The archive ingredients are the [exact module kernel](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/MODULE_PROFILE_THEOREM.md), the [path-normalized tower port](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/symmetry_port_return_20261113/ports/PROOF.md), and the [acyclic-variable size argument](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/session282_chanpak_20261112/targeting/PROOF.md). A future exact selector needs to control this mixed response or engineer it to vanish at each rung, rather than inferring it from independent marked states.

## Exact replay (lexicographic masks)

```js
function arch(n,m){const A=Array.from({length:n},()=>new Uint8Array(n));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let r=(m>>k++)&1;A[i][j]=1-r;A[j][i]=r}return A}
function strong(A){for(let v=0;v<A.length;v++){let b=1<<v,old=-1;while(old!==b){old=b;for(let i=0;i<A.length;i++)if((b>>i)&1)for(let j=0;j<A.length;j++)if(A[i][j])b|=1<<j}if(b!==(1<<A.length)-1)return false}return true}
function sk(A,a,b){const n=A.length, mult=Array(n).fill(1);mult[0]=a;mult[1]=b;const w=Array(n).fill(1);for(let i=1;i<n;i++)w[i]=w[i-1]*(mult[i-1]+1);const full=w[n-1]*(mult[n-1]+1)-1;const dp=new Int32Array((full+1)*n);for(let i=0;i<n;i++)dp[w[i]*n+i]=1;for(let z=1;z<=full;z++)for(let i=0;i<n;i++)if(dp[z*n+i])for(let j=0;j<n;j++)if(A[i][j]&&Math.floor(z/w[j])%(mult[j]+1)<mult[j])dp[(z+w[j])*n+j]+=dp[z*n+i];let s=0;for(let j=0;j<n;j++)s+=dp[full*n+j];return s}
function p2(A){const n=A.length,N=1<<n,dp=new Int32Array(N*n),val=new Int32Array(N);val[0]=1;for(let j=0;j<n;j++)dp[(1<<j)*n+j]=1;for(let B=1;B<N;B++)for(let i=0;i<n;i++){const x=dp[B*n+i];val[B]+=x;if(x)for(let j=0;j<n;j++)if(A[i][j]&&!(B>>j&1))dp[(B|1<<j)*n+j]+=x}let s=0;for(let k=0;k<N;k++)s+=val[k]*val[N-1-k];return s}
const expect=[
[5,88,[[9,3],[5,2]]],[5,258,[[9,3],[5,3]]],
[6,2200,[[43,36,8],[45,48,16],[12,18,8]]],
[6,2264,[[43,36,8],[45,50,16],[12,18,8]]]
];
for(const [n,m,W] of expect){
 const A=arch(n,m); if(!A[0][1]||!strong(A)) throw Error(m);
 for(let i=1;i<n;i++)for(let j=1;j<n;j++)
   if(sk(A,i,j)!==(W[i-1]?.[j-1]??0)) throw Error([m,i,j]);
 if(p2(A)!==(n===5?84:424))throw Error(m);
}
for(let n=3;n<=4;n++){
 const seen=new Map();
 for(let mask=0;mask<2**(n*(n-1)/2);mask+=2){
   const A=arch(n,mask);if(!strong(A)) continue;
   const key=[sk(A,1,1),p2(A)];
   for(let j=2;j<n;j++)key.push(sk(A,j,1),sk(A,1,j));
   const data=[];
   for(let i=1;i<n;i++)for(let j=1;j<n;j++)data.push(sk(A,i,j));
   const k=key.join(), v=data.join();
   if(seen.has(k)&&seen.get(k)!==v)throw Error([n,mask]);
   seen.set(k,v);
 }
}
```
