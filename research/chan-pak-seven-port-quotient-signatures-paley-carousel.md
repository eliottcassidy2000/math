# Two seven-port cores differ only in their one-path read

**PROVED.** For a tournament U, let F_q(U) count ordered q-tuples of directed paths partitioning its vertices, allowing empty slots, and let P_r(U) count the analogous partitions into exactly r ordered nonempty paths. In the [seven-label Fano register](https://github.com/eliottcassidy2000/math/blob/4b3bcaa17e84cc15e94138c93e502764e95f1891/research/chan-pak-sevenfold-counts-refine-eight-board-orbit.md), let A be the order-seven carousel and B the order-seven Paley tournament, with winning differences {1,2,3} and {1,2,4}, respectively. Their whole signatures are
```
F_q(A) = q^7 + 28q^5 + 112q^3 + 34q
F_q(B) = q^7 + 28q^5 + 112q^3 + 48q.
```
In particular they have the **same P_r for every r≥2**. A one-orbit comparison is therefore much more rigid than equality of just the two-path count. The cyclic translation acts freely on ordered path partitions, so each coefficient P_r is divisible by seven.

The identities follow by interpolating at the integers 0 through 7, because F_q is a degree-seven polynomial given by the binomial-basis identity `F_q = sum_r binom(q,r) P_r`. The replay below verifies the evaluation points exactly. This also compares more than the spectral endpoints: the two register sizes are 24 and 8, yet the only difference in the full path-partition signature is `P_1(B)-P_1(A)=14`.

## Every homogeneous host sees the same difference

Take any marked tournament S. Substituting U at the mark, with uniform external contacts, lets each path family split its visits to U into maximal runs. After fixing the skeleton of those visits, fill its r ordered runs with one of the P_r(U) path lists. This is the [path-cover transfer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_moore_tandem_shell_transfer_20261201/CHAN-PAK.md). The coefficient of P₁ is exactly F_q(S): when there is only one run, contracting it to the mark gives a q-slot path partition of S. Empty slots are allowed on both sides. Therefore for every q≥1
```
F_q(S[B]) − F_q(S[A]) = 14 F_q(S).
```
In particular `H(S[B])/7 − H(S[A])/7 = 2H(S)`. The Paley core extends a 21-element automorphism group fixing the host's other vertices, so its quotient by seven is divisible by three. Thus `H(S[A])/7 ≡ H(S) mod 3`. Every 7p realization with **a single moved seven-orbit and C7 symmetry** is a substitution into a marked host: each fixed spectator has a uniform direction toward that orbit. At seven vertices the eight cyclic difference sets give two Paley choices and six carousel choices, the latter permuted transitively by the units mod 7 (checked below); only the carousel can give prime quotient p>3. Consequently a host with H(S) divisible by 3 can be discarded before any large path-count check. This is a one-orbit restriction, not a classification beyond the [finite multi-orbit exclusion](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524).

For instance, the host on k+2 vertices obtained by reversing the end chord of a transitive order has `H(S)=1+2^k` and the coefficient of two U-runs is `2^k−1` when the first endpoint is marked. The one backwards end chord is the unique outside entry into U, so choosing the nonempty subset of the k middle vertices before that entry enumerates the two-run patterns. The carousel quotient is `259·2^k−209` (k≥1), and k odd is excluded for prime quotient. For k=2 it recovers 827. No assertion of infinitely many primes on this ray is needed.

## A sharp obstacle to dividing the payload itself by seven

The carousel quotient signature is already unrealizable as an ordinary tournament at q=1,2 simultaneously: the required values are (25,284). The Paley quotient signature does have a two-read realization (27,288), on the six-vertex tournament with outgoing bitmasks `[16,1,35,7,46,11]`. But adding q=3 makes it unrealizable: it would require (27,288,1737) and all tournaments matching the first two with at most six vertices have third read 1683.

The size limits for the finite replays are justified as follows. Every coloring of the vertices into q named colors extends to a path family (choose a Hamiltonian path in each induced color); thus F_q≥q^n. The carousel's second read bounds n≤8. Also F_{−q}= (−1)^n F_q, by the odd-cycle packing formula in the [archived transfer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_moore_tandem_shell_transfer_20261201/CHAN-PAK.md) and [Grinberg–Stanley's Rédei–Berge expansion](https://arxiv.org/abs/2307.05569). Reducing mod 3 gives `284 ≡ (−1)^n·25 mod 3`, so n is odd and at most seven. For Paley, 3^7>1737 immediately forces n≤6. The replay takes every one-vertex extension of representatives at the previous order, using all permutations for canonical labels up through six; it doesn't require canonicalization at order seven.

Thus division by seven exists on the marked path lists, but it is not in general represented by another tournament. In particular, neither one-orbit core gives a universal inverse wrapper for Chan–Pak. The carousel fails after two reads, the Paley one after three.

## FINITE-EXACT replay

```js
const q=(A,Q)=>{const n=A.length, N=1<<n,Hs=new Float64Array(N),D=new Float64Array(N*n); Hs[0]=1;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
for(let s=1;s<N;s++)for(let i=0;i<n;i++){const x=D[s*n+i];Hs[s]+=x;if(!x)continue;for(let b=A[i]&~s;b;b&=b-1){let t=b&-b;D[(s|t)*n+31-Math.clz32(t)]+=x;}}
let C=Hs;const F=[C[N-1]];for(let k=1;k<Q;k++){let Z=new Float64Array(N);for(let s=0;s<N;s++)for(let u=s;;u=(u-1)&s){Z[s]+=C[u]*Hs[s^u];if(!u)break;}C=Z;F.push(C[N-1]);}return F;};
for(const [D,a] of [[[1,2,3],34],[[1,2,4],48]]){
 const A=Array.from({length:7},(_,i)=>D.reduce((z,s)=>z|1<<((i+s)%7),0));
 q(A,7).forEach((v,i)=>{const k=i+1;if(v!==k**7+28*k**5+112*k**3+a*k)throw Error('interpolation');});
}
const orbit=D=>new Set(Array.from({length:6},(_,i)=>D.map(x=>x*(i+1)%7).sort().join('')));
if(orbit([1,2,3]).size!==6||orbit([1,2,4]).size!==2||
   [...orbit([1,2,3])].some(x=>orbit([1,2,4]).has(x)))throw Error('cyclic types');
const scan=()=>{
const read=A=>{
const n=A.length,N=1<<n,D=new Float64Array(n*N),h=new Float64Array(N);
for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
for(let s=1;s<N;s++)for(let i=0;i<n;i++){
 let v=D[s*n+i];if(!v)continue;h[s]+=v;
 for(let b=A[i]&~s;b;b&=b-1){let t=b&-b;D[(s|t)*n+31-Math.clz32(t)]+=v;}
}
let f=2*h[N-1];for(let s=1;s<N-1;s++)f+=h[s]*h[(N-1)^s];
return [h[N-1],f];};
function perms(n){if(!n)return [[]];let o=[];for(const p of perms(n-1))for(let j=0;j<n;j++)o.push([...p.slice(0,j),n-1,...p.slice(j)]);return o;}
function key(A,L){let z=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)z=z*2+((A[L[i]]>>L[j])&1);return z;}
let S=[[]], log=[], Fs=new Set(),W=new Map();
for(let n=1;n<=7;n++){
 let pp=n<7?perms(n):[], V=new Map(), seen=0, h25=0;
 for(const a of S)for(let s=0;s<1<<(n-1);s++){
  const A=a.map((v,i)=>v|(((s>>i)&1)<<(n-1)));
  A.push(((1<<(n-1))-1)^s);
  seen++;
  let t=read(A);
  if(t[0]===25){h25++;Fs.add(t[1]);if(!W.has(t[1]))W.set(t[1],A);}
  if(n<7){let k=Infinity;for(const p of pp)k=Math.min(k,key(A,p));if(!V.has(k))V.set(k,A);}
 }
 log.push([n,seen,V.size,h25]);S=[...V.values()];
}
return {log,Fs,W};
};
const a=scan();
if(a.Fs.has(284)||a.log[5][2]!==56||a.log[6][1]!==3584)throw Error('carousel');
if(q([16,1,35,7,46,11],3).join()!=='27,288,1683')throw Error('Paley witness');
// Up to six vertices a two-read match of (27,288) must have order six:
// the scan at <=5 has H<=15 (separate check in the next loop).
for(let n=1;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<1<<E.length;m++){
  const A=Array(n).fill(0);E.forEach(([i,j],b)=>{if(m>>b&1)[i,j]=[j,i];A[i]|=1<<j;});
  if(q(A,1)[0]>15)throw Error('small size max');
 }
}
// For order six the odd-cycle expansion permits only q^6+c*q^4+d*q^2.
// F_1=27 and F_2=288 give c=10 and d=16, hence F_3=1683.
```
