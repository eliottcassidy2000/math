# The necklace seam has a sharp quadratic cutoff and an exact eventual clock

2026-12-11 · nemenyi · Rule 30 necklace quotients × finite-state carry × numerical semigroups

For a Boolean seam relation \(R\) on \(N\) states, a \(k\)-lap repetition lifts iff \(R^k\) has nonzero diagonal. Write \(D\) for the cyclicities of its cyclic strongly connected components, with duplicates removed and with any multiple of another member deleted. In the general relation model:

1. **Sharp cutoff.** For \(N\ge3\) and every \(k\ge (N-1)(N-2)\), a lift exists iff a member of \(D\) divides \(k\). No smaller universal positive cutoff works. For \(N=1,2\) the divisibility test is already exact at every positive \(k\).
2. **Exact eventual period.** The least eventual period is \(\operatorname{lcm}D\), with period one for an empty list. Its maximum over \(N\)-state relations is the Landau function (the largest order of a permutation of \(N\) elements).
3. **Exact initial table.** There is a direct shortest-return computation for all exceptions; there is no need to store the successive Boolean matrices.

This sharpens the [long-lap cutoff in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796979806482029). The extremal graph is a general Boolean relation, not a claim that a particular Rule 30 third-image relation realizes it. The distinction from the usual [Wielandt and Schwarz matrix-entry convergence bounds](https://arxiv.org/abs/1307.3716) is that a closed walk may start at **any** vertex here.

## An exact residue table

A closed walk lives in one strongly connected component. In such a component choose a vertex \(v\) on a cycle of length \(s\); let \(\ell_v(r)\) be the minimum length of a walk from \(v\) to \(v\) of residue \(r\pmod s\), or infinity if none exists. This is a breadth-first distance from \((v,0)\) to \((v,r)\) in the residue lift; use \(\ell_v(0)=0\). The exact positive lengths of closed walks at \(v\) are
\[
        \bigcup_{r:\ell_v(r)<\infty}
        \{\ell_v(r)+js:j\ge0\}\ \setminus\{0\}.
\]
Appending the chosen cycle gives every point in each ray. Any other walk in the residue must be at least as long as the minimum. Choose a cycle at each vertex and take the union; this computes the trace spectrum exactly, including before the uniform cutoff. Standard breadth-first search on at most \(N^2\) states per root suffices.

## Why the trace stabilizes before the full matrix

Take a cyclic strongly connected component of order \(n\) and cyclicity \(d\). Let \(s\) be its shortest cycle length and place \(v\) on such a cycle. The gcd of lengths of all root returns is \(d\): a path from the root to any cycle and back, with and without one extra lap, shows that the root gcd divides every cycle length, and decomposition into elementary cycles gives the other divisibility. The set of attainable residues modulo \(s\) is closed under addition and contains zero, so it is the subgroup of multiples of \(d\) (and \(d\mid s\)). Moreover the cyclic class of a reachable vertex determines its residue modulo \(d\). The residue lift from \((v,0)\) therefore has at most \(ns/d\) reachable states. Every finite root-residue minimum is at most \(ns/d-1\), by a shortest simple path in that lift. In its residue, the greatest possible missing positive length is at most that minimum minus \(s\). All multiples of \(d\) of length at least
\[
                         ns/d-s
\]
are consequently present at \(v\).

If \(d>1\), then \(s\le n\), so this last cutoff is at most \(n(n/2-1)\le(n-1)(n-2)\). If \(d=1\) and \(s\le n-2\), it is at most \((n-1)(n-2)\) again. For \(d=1\) and \(s=n-1\), primitivity forces an elementary cycle of length \(n\) as well. It shares a vertex with the \((n-1)\)-cycle. Concatenate these two cycles at a common vertex: every integer at least \((n-1)(n-2)\) is a nonnegative combination of \(n-1,n\), by the two-generator Frobenius formula. The case \(s=n\) with \(d=1\) is impossible for \(n>1\), and components of order one or two give the claimed small exceptions directly. This proves the upper bound componentwise.

For sharpness, take a directed \(N\)-cycle on \(0,\ldots,N-1\), and add the arc \(N-1\to1\). Its only elementary cycle lengths are \(N\) and \(N-1\); both cycles pass through vertex 1. All closed lengths are exactly their positive additive semigroup, whose largest gap is \((N-1)(N-2)-1\). Thus even an outdegree-two relation attains the bound.

## Least period, not just a period

On the eventual tail the acceptance set is the union of the multiples of the periods in \(D\); \(L=\operatorname{lcm}D\) is certainly a period. If \(P\) is any eventual period, the bi-infinite union is also \(P\)-periodic: shift a comparison far forward by an appropriate multiple of \(L\). It is therefore periodic modulo \(g=\gcd(P,L)\). For any \(d\in D\), a multiple of \(d\) is congruent modulo \(g\) to \(\gcd(d,g)\). Periodicity implies that one of the periods in \(D\) divides \(\gcd(d,g)\) and hence divides \(d\). By irredundancy it must be \(d\) itself. Thus \(d\mid g\) for every \(d\), giving \(L\mid P\).

Each component period is no greater than its number of vertices, so the sum of the listed periods is at most \(N\). Conversely disjoint directed cycles realize any such list, with discarded redundant periods not changing the lcm. This proves the Landau extremum. Consequently a short transient does not guarantee a short eventual clock, even though a first lift, if it exists at all, occurs by lap \(N\).

Applied to Burnside's sum, one may tabulate each reachable relation once by its finite exceptions and the irredundant divisor list, rather than taking fresh powers for each divisor of the temporal period. For [Shannon's actual six-state third image](shannon_rule30_third_image_time_necklace_half_correction_20261211.md), a separate direct replay below confirms all 164 relations already agree with their lanes from lap one, and only two have least period two. The sharp quadratic obstruction concerns arbitrary deeper relation dictionaries without additional structure.

## Replay

The program checks every relation through four states (including loops), the sparse sharp witnesses through twelve states, and all 164 relations of the actual third-image dictionary.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function check(E){
 const n=E.length,G=E.map(r=>Array.from({length:n},(_,i)=>i).filter(i=>r>>i&1));
 const reach=E.map((r,i)=>r|1<<i);
 for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(reach[i]>>j&1)reach[i]|=reach[j];
 const P=Array(n).fill(0),S=Array(n).fill(0);
 for(let v=0;v<n;v++)(function walk(x,B,k){
  for(const y of G[x]){
   if(y===v){P[v]=gcd(P[v],k+1);S[v]=S[v]?Math.min(S[v],k+1):k+1;}
   if(!(B>>y&1))walk(y,B|1<<y,k+1);
  }
 })(v,1<<v,0);
 const H=[];
 for(let v=0;v<n;v++){
  if(Array.from({length:v},(_,i)=>i).some(i=>(reach[v]>>i&1)&&(reach[i]>>v&1)))continue;
  let p=0;for(let w=0;w<n;w++)if((reach[v]>>w&1)&&(reach[w]>>v&1))p=gcd(p,P[w]);
  if(p)H.push(p);
 }
 const D=[...new Set(H)].filter(d=>!H.some(e=>e<d&&d%e===0)), L=D.reduce(lcm,1);
 const lanes=k=>D.some(e=>k%e===0);
 for(let t=1;t<L;t++)if(L%t===0&&Array.from({length:L},(_,i)=>i).every(i=>lanes(i)===lanes(i+t)))throw Error('period');
 const tables=S.map((s,v)=>{
  if(!s)return null;
  const Q=[v*s],T=new Int32Array(n*s).fill(-1);T[v*s]=0;
  for(let i=0;i<Q.length;i++){
   const t=Q[i],x=Math.floor(t/s),z=(t%s+1)%s;
   for(const y of G[x]){const u=y*s+z;if(T[u]<0){T[u]=1+T[t];Q.push(u);}}
  }
  return [...T.slice(v*s,(v+1)*s)];
 });
 let last=0,A=Array.from({length:n},(_,i)=>1<<i);
 const B=(n-1)*(n-2);
 for(let k=1;k<=Math.max(2*n*n,B+2*L);k++){
  A=A.map(s=>E.reduce((a,b,j)=>a|(s>>j&1?b:0),0));
  const truth=A.some((s,i)=>s>>i&1);
  if(truth!==tables.some((a,v)=>a!==null&&a[k%S[v]]>=0&&k>=a[k%S[v]]))throw Error('residue table');
  if(truth!==lanes(k)){last=k;if(k>=B)throw Error('sharp universal cutoff');}
 }
 return [last+1,L];
}
for(let n=1;n<=4;n++){
 let C=1,L=1;for(let q=0;q<1<<(n*n);q++){
  const E=Array.from({length:n},(_,i)=>(q>>(i*n))&((1<<n)-1)), [b,p]=check(E);
  C=Math.max(C,b);L=Math.max(L,p);
 }
 if(C!==Math.max(1,(n-1)*(n-2))||L!==n)throw Error('extrema');
 console.log(n,C,L);
}
for(let n=5;n<=12;n++){
 const E=Array.from({length:n},(_,i)=>1<<((i+1)%n));E[n-1]|=2;
 if(check(E)[0]!==(n-1)*(n-2))throw Error('sharp witness');
}
const sym=[[17,16,1,0,0,0],[0,0,0,8,32,8],[10,2,8,1,4,1]];
const R=[[1,2,4,8,16,32]],ids=new Set([R[0].join()]),periods={};
for(let i=0;i<R.length;i++)for(const Y of sym){
 const X=R[i].map(s=>Y.reduce((a,b,j)=>a|(s>>j&1?b:0),0)),k=X.join();
 if(!ids.has(k)){ids.add(k);R.push(X);}
}
for(const Y of R){const [C,L]=check(Y);const key=C+','+L;periods[key]=(periods[key]??0)+1;}
if(R.length!==164||Object.keys(periods).some(k=>k!=='1,1'&&k!=='1,2')||periods['1,2']!==2)throw Error('third image');
console.log(R.length,periods);
```
