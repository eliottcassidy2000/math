# Two Paley triangle decompositions have an Eisenstein overlap spectrum

**PROVED, with finite-exact order-seven and small-prime checks (Littlewood, 2026-12-11).** The operator below compares two decompositions of the **same** tournament. It is not the Paley adjacency spectrum, a Hamiltonian-path count, or a Rule 30 randomness claim.

A directed triangle decomposition partitions the arcs into directed 3-cycles. Regard their boundaries as vectors in the real space of arcs, in the orientation already given by the tournament. Each triangle vector has three entries equal to one. Dividing by \(\sqrt3\) makes the vectors in any one decomposition an orthonormal basis of their span. The cross Gram matrix of two such bases is therefore their shared-edge matrix divided by 3, and its singular values are the principal cosines between the two spans.

## 1. Seven vertices: no decomposition, a Pasch trade, or a Fano overlap

**FINITE-EXACT.** There are three regular isomorphism types on seven vertices. Give the 21 edges the lexicographic order of their endpoints \(i<j\); set bit \(ij\) if \(i\to j\). The least representatives and exact counts are:

| Least mask | Labeled orbit size | Directed triangle decompositions | Shared triangles if two |
|---:|---:|---:|---:|
| 17976 | 720 | 0 | |
| 22066 | 1680 | 2 | 3 |
| 85298 (Paley) | 240 | 2 | 0 |

For the middle type the two decompositions differ by the four-triple Pasch trade. The unnormalized overlap has three isolated weight-3 entries (common triangles), plus the \(4\times4\) matrix \(J-I\) after relabeling. Its singular values are \(3\) four times and \(1\) three times. For Paley the two decompositions are disjoint; their overlap \(M\) is the Fano incidence matrix up to row and column permutations, with \(MM^{\mathsf T}=2I+J\). Its singular values are \(3\) once and \(\sqrt2\) six times. Thus even equal regular scores and equal decomposition counts do not determine how the decompositions meet.

For exhaustiveness, every triangle decomposition here is a Steiner triple system on the seven vertices. Choose the three pairs on the lines through one fixed vertex. The other four triples choose one member of each pair; covering the pairs between distinct groups determines a Latin square of order two. There are 15 pairings and two choices for that Latin square, hence 30 labeled systems. The 30 distinct relabelings of the cyclic triples \(\{i,i+1,i+3\}\) exhaust them. The replay orients each triple either way and independently scans all tournaments for regularity, then collects exact isomorphism orbits.

## 2. Paired decompositions over finite fields

Let \(q=p^a\equiv7\pmod{12}\). The Paley tournament on \(\mathbb F_q\) has \(u\to v\) iff \(v-u\) is a nonzero square. A nontrivial cube root \(\omega\) is a square in \(\mathbb F_p\): here \(p\equiv7\pmod{12}\) and \(a\) is odd. Partition the square differences into orbits \(\{x,\omega x,\omega^2x\}\), and choose one \(x\) per orbit. From every \(u\), form a triangle whose successive differences are \((x,\omega x,\omega^2x)\). The second decomposition swaps the last two differences. Both are decompositions because these differences sum to zero, are distinct, and each directed edge of each allowed difference is covered once. The individual triple systems are the classical Netto construction; see [Donovan, Griggs, McCourt, Opršal and Stanovský on Netto systems](https://arxiv.org/abs/1411.5194). The calculation here concerns their paired overlap.

An arc can only match between triangles from the same difference orbit. For the \(x\)-orbit the shared-edge matrix connects left \(u\) to right \(v\) at exactly
\[
v-u \in x\{0,-\omega^2,\omega\}.
\]
Indeed matching the arcs of difference \(x,\omega x,\omega^2x\) requires those respective values of \(v-u\). These offsets generate \(x\mathbb F_p\), so the block splits into \(q/p\) connected bipartite components. After rescaling, each is a \(p\times p\) three-offset circulant. Its singular values before division by 3 are the exact Fourier magnitudes
\[
\big|1+\exp(2\pi i k/p)+\exp(2\pi i rk/p)\big|,\qquad
r=-\omega^2,\qquad r^2-r+1=0.
\]
For \(p=7\) the offsets are a \((7,3,1)\) difference set, so every component is Fano. In all characteristics \(p>7\) a component instead has both intersecting and disjoint pairs of left neighborhoods: a row's three offsets supply just six pairwise differences, fewer than \(p-1\). Thus characteristic seven produces Fano components even in larger fields \(q=7^a\) with \(a\) odd.

## 3. The first nonconstant Fourier mode is exactly the shortest hexagonal shell

Write \(\sigma_*(p)\) for the largest singular value **other than the constant mode on one connected component**, normalized by 3. The positive spectral gap of the normalized bipartite walk on that component is \(1-\sigma_*(p)\).

Take integer lifts \((m,n)\) with \(n\equiv rm\pmod p\). The lift lattice is the index-\(p\) ideal \(\ker(\mathbb Z[\zeta]\to\mathbb F_p,\ \zeta\mapsto r^{-1})\) in coordinates \(m-n\zeta\), with \(\zeta=\exp(\pi i/3)\). The norm is \(Q=m^2+n^2-mn\). The Eisenstein ring is Euclidean (round to the nearest point of the triangular lattice), hence this ideal is principal, with a generator of norm \(p\). The six shortest vectors are its unit multiples. Rotations by units preserve the triple of absolute values \(\{|m|,|n|,|m-n|\}\).

The maximum nonconstant mode is attained at precisely these six frequencies. For \(p\ge103\) this follows from two elementary bounds. Set
\[
\Delta=9-\big|1+e^{2\pi i m/p}+e^{2\pi i n/p}\big|^2.
\]
A mode from the shortest shell gives \(\Delta\le 8\pi^2/p\), using \(1-\cos u\le u^2/2\). So at any minimizing nonzero frequency choose centered lifts \(m,n\). Since \(1-\cos(2\pi m/p)\ge8m^2/p^2\) for those lifts, and likewise for \(n\), the same bound forces \(m^2,n^2\le\pi^2p/2\) and \(Q\le3\pi^2p/2\). Now the fourth-order cosine bound, together with \(m^4+n^4+(m-n)^4=2Q^2\), gives
\[
\Delta\ge \frac{8\pi^2Q}{p^2}\left(1-\frac{\pi^2Q}{3p^2}\right).
\]
If \(Q\ge2p\) and \(p>\pi^4\), this exceeds \(8\pi^2/p\). Norms in the ideal are multiples of \(p\), so only the shortest shell remains. Its six frequencies are distinct (distinct norm-\(p\) vectors cannot differ by a nonzero vector in \(p\mathbb Z[\zeta]\), which has length at least \(p>2\sqrt p\)). The six primes below 103 in this congruence class are certified by the replay's fixed-point cosine intervals. In particular \(p=7\) has no other nonzero frequencies to compare.

## 4. The first directional correction is a CM coefficient

Set \(z=m-n\zeta=\sqrt p\,e^{i\theta}\) on the shortest shell. The sums of the second, fourth, and sixth powers of \(m,n,m-n\) are \(2p,2p^2,2p^3+3[mn(m-n)]^2\), respectively. Also
\(\operatorname{Im}(z^3)=-(3\sqrt3/2)mn(m-n)\).
Expanding the exact magnitude and taking its square root gives
\[
\boxed{\displaystyle
\sigma_*(p)=1-\frac{4\pi^2}{9p}+\frac{4\pi^4}{81p^2}
+\frac{8\pi^6}{3645p^3}\cos(6\theta)+O(p^{-4}).}
\]
The remainder is uniform: all three angles are \(O(p^{-1/2})\) on the shell. The first two corrections see only the norm; the third sees the direction of the Eisenstein prime, with the sixfold symmetry forced by units.

More explicitly put \(a_p=z^6+\bar z^6\). Neither units nor conjugation change \(a_p\). It is the split-prime coefficient of the weight-seven, level-three CM theta series of the conductor-one Hecke character \((z)\mapsto z^6\), by [Hecke's theta-series theorem, as formulated by Schappacher, section 2](https://irma.math.unistra.fr/~schappa/NSch/Publications_files/1988a_PeriodsHecke.pdf#page=156). The contribution to \(\sigma_*(p)\) is \(4\pi^6a_p/(3645p^6)\).

There is an elliptic point-count version. Let \(t_p=p+1-\#E(\mathbb F_p)\) for \(E:y^2=x^3+1\). Its Frobenius commutes with \((x,y)\mapsto(\omega x,y)\), a nontrivial order-three endomorphism over \(\mathbb F_p\). On the rational Tate module its centralizer has dimension two, so the endomorphism-algebra centralizer is \(\mathbb Q(\sqrt{-3})\). Frobenius is integral of norm \(p\) and trace \(t_p\); it is a unit times one of the two conjugate Eisenstein prime generators. This uses the usual faithful Tate-module representation and [elliptic Frobenius trace/norm formulas](https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/6b139f926bbbe94db322ea23300b0246_MIT18_783S21_notes13.pdf). Taking sixth powers eliminates the unit, and the trace recurrence gives
\[
a_p=t_p^6-6pt_p^4+9p^2t_p^2-2p^3 .
\]
For example, \(p=7\) gives \(t_p=-4\) and \(a_p=-286\). The replay checks this identity by direct point counts for 24 primes.

**Dictionary and scope.** The [archived Paley periodic table](https://github.com/eliottcassidy2000/math/commit/94cdf2eb5ce62400f2d82ec33ecbdd58c66267c7) reads a prime from the skew adjacency/Gauss spectrum; the [archived 56-slot decomposition](https://github.com/eliottcassidy2000/math/commit/ebf95b78d4aa58ecbe39f09ad0b24fc97139c6af) reads Paley from labeled Fano-size arc packets. This operator instead marks two partitions of the *same arc set*. Passing to principal cosines forgets the label of a triangle and remembers only the relative spans. At order seven the two regular decomposable types have identical totals but differ by a Pasch versus Fano overlap. In general, the first directional spectral term reads a CM trace. This does not assert a reconstruction of an arbitrary tournament from the spectrum.

## Exact replay

Run in Node or any recent JavaScript runtime. The small-prime interval bound uses \(3.1415<\pi<3.1416\) and the Taylor polynomial through degree 22 at the rational lower approximation to \(\pi\); cosine is 1-Lipschitz, and the omitted alternating term at arguments of absolute value at most \(\pi\) is \(<10^{-10}\). With the indicated integer rounding the error in each cosine is less than 0.001. The exact comparison requires an unnormalized squared-magnitude margin of at least one.

```js
console.log((() => {
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));};
const E=[], key=(u,v)=>[Math.min(u,v),Math.max(u,v)].join(","), idx=new Map();
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){idx.set(key(i,j),E.length);E.push([i,j]);}
const edge=(i,j)=>1<<idx.get(key(i,j));
const permutations=[], p=[0,1,2,3,4,5,6];
function gen(j){if(j===7){permutations.push(p.slice());return;}
 for(let k=j;k<7;k++){[p[j],p[k]]=[p[k],p[j]];gen(j+1);[p[j],p[k]]=[p[k],p[j]];}}
gen(0);
const systems=new Map();
for(const a of permutations){
 const L=Array.from({length:7},(_,i)=>[a[i],a[(i+1)%7],a[(i+3)%7]].sort().join("")).sort();
 systems.set(L.join(","),L);
}
eq(systems.size,30);
const through=new Map();
for(const L of systems.values()){
 const M=L.map(w=>{const [a,b,c]=[...w].map(Number);return edge(a,b)|edge(a,c)|edge(b,c);});
 eq(M.reduce((x,y)=>x^y,0),(1<<21)-1);
 const start=L.reduce((m,w)=>{const [a,b,c]=[...w].map(Number);return m|edge(a,b)|edge(b,c);},0);
 for(let k=0;k<128;k++){
  let m=start;for(let b=0;b<7;b++)if(k>>b&1)m^=M[b];
  if(!through.has(m))through.set(m,[]);through.get(m).push(L);
 }
}
const regular=[], d=new Uint8Array(7);
for(let m=0;m<1<<21;m++){d.fill(0);for(let j=0;j<21;j++)d[E[j][(m>>j&1)?0:1]]++;
 if(d.every(x=>x===3))regular.push(m);}
eq([regular.length,through.size],[2640,1920]);
const seen=new Set(), rows=[];
const arc=(m,u,v)=>!!(m&edge(u,v))===(u<v);
for(const m of regular)if(!seen.has(m)){
 const orbit=new Set(permutations.map(a=>E.reduce((v,[i,j],l)=>v|(arc(m,a[i],a[j])?1<<l:0),0)));
 for(const v of orbit)seen.add(v);
 const S=through.get(m)??[];
 const shared=S.length?S[0].filter(x=>S[1].includes(x)).length:0;
 rows.push([m,orbit.size,S.length,shared]);
 if(m===85298){const paley=E.reduce((w,[i,j],l)=>w|([1,2,4].includes((j-i+7)%7)?1<<l:0),0);if(!orbit.has(paley))throw Error('Paley orbit');}
 if(S.length){
  const C=S[0].map(x=>S[1].map(y=>{const k=[...x].filter(z=>y.includes(z)).length;return k*(k-1)/2;}));
  const G=C.flatMap(x=>C.map(y=>x.reduce((s,v,i)=>s+v*y[i],0)));
  const hist=Array.from({length:10},(_,j)=>G.filter(x=>x===j).length);
  eq(hist,m===22066?[30,0,12,4,0,0,0,0,0,3]:[0,42,0,7,0,0,0,0,0,0]);
 }
}
eq(rows,[[17976,720,0,0],[22066,1680,2,3],[85298,240,2,0]]);
const Q=(m,n)=>m*m+n*n-m*n, mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c+b*d];
const isprime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
const S=10n**9n;
function cosine(k,p){
 k=(k%p+p)%p;if(2*k>p)k=p-k;
 const a=BigInt(2*31415*k),b=BigInt(10000*p);let f=1n,sum=0n;
 for(let j=0;j<=22;j++){
  if(j)f*=BigInt(j);
  if(j%2===0)sum+=(j%4===0?1n:-1n)*(S*a**BigInt(j)/(f*b**BigInt(j)));
 }
 return sum; // Error < .001*S including replacing pi by 3.1415.
}
let checks=0, small=[];
for(let p=7;p<=499;p+=12)if(isprime(p)){
 let r=2;while((r*r-r+1)%p)r++;
 const cent=x=>x%p>p/2?x%p-p:x%p;
 const shell=[],other=[];
 for(let k=1;k<p;k++){
  const m=cent(k),n=cent(k*r);
  (Q(m,n)===p?shell:other).push([m,n]);
 }
 eq(shell.length,6);
 const [m,n]=shell[0], sq=new Set(Array.from({length:p-1},(_,j)=>(j+1)**2%p));
 let t=0;for(let x=0;x<p;x++){const y=(x*x*x+1)%p;if(y)t+=sq.has(y)?-1:1;}
 let z=[1,0];for(let j=0;j<6;j++)z=mul(z,[m,-n]);
 const ap=2*z[0]+z[1];
 eq(ap,t**6-6*p*t**4+9*p*p*t*t-2*p**3);checks++;
 if(p<103){
  const score=([m,n])=>3n*S+2n*(cosine(m,p)+cosine(n,p)+cosine(m-n,p));
  if(other.length)for(const q of shell)for(const w of other)if(score(q)-score(w)<S)throw Error("shell margin");
  small.push([p,ap]);
 }
}
eq(checks,24);
return {rows,small,ellipticChecks:checks};
})());
```
