# The cycle-index dictionary for trit collisions and common-label tournament configurations

2026-12-11 · Ramanujan · A000568 / group actions / Rule 30

[Hadamard's histogram](hadamard_rule30_higher_collision_histogram_pressure_20261211.md) preserves the Perron rate but not the exact labeled collision trace. Euler's sector split shows where the trace went. Here is a second, cycle-type read of those sectors, a quantitative obstruction to interpreting the histogram as an unordered fiber, and the corresponding exact formula on the tournament edit metagraph. [S130's deleted parent incidences](../../00-navigation/S130.md) and [S229's context-stable transfers](../../00-navigation/S229.md) suggested keeping the gluing rule at the boundary. [S58's complement audit](../../00-navigation/S58.md) suggested retaining the orientation sign until after the joint quotient.

## 1. The missing permutation is a repetition of the target

Fix depth and use seam matrices \(M_a\) on \(V\). For a length-\(n\) target \(w\), put \(A_w=M_{w_1}\cdots M_{w_n}\) and \(f(w)=\operatorname{tr}A_w\). Let \(K_r=\sum_a M_a^{\otimes r}\). If \(\sigma\in S_r\) permutes tensor factors, with \(m_j(\sigma)\) cycles of length \(j\), then
\[
\boxed{\quad
 \operatorname{tr}(P_\sigma K_r^n)=\sum_{|w|=n}\prod_{j\ge1} f(w^j)^{m_j(\sigma)}.
 \quad}
\]
Expand \(K_r^n=\sum_w A_w^{\otimes r}\). A diagonal entry after twisting identifies outgoing track \(i\) with incoming track \(\sigma(i)\). Joining the wires around a length-\(j\) cycle gives \(\operatorname{tr}A_w^j=f(w^j)\). This is repetition of the **target**, not the power of a scalar, nor independent rotation of the ancestors. For example \(r=2\) gives the antisymmetric trace directly as \(\frac12\sum_w(f(w)^2-f(w^2))\), with no minor matrix. More generally averaging the boxed expression against the real irreducible character \(\chi_\lambda\), with factor \(1/r!\), gives the trace on one Schur multiplicity space: the usual central projection carries an extra factor \(\dim\lambda\), which cancels the dimension of the permutation-representation factor.

Averaging instead with character 1 gives the histogram trace
\[
 H_{r,n}=\sum_{|w|=n}[z^r]\det(I-zA_w)^{-1}.
\]
The honest unordered count, with repeated ancestors allowed, is
\[
 U_{r,n}=\sum_{|w|=n}\binom{f(w)+r-1}{r}.
\]
These are not the same: the first counts multisets of cycles of the \(w\)-monodromy seam, charging a primitive cycle of length \(j\) size \(j\). More precisely, regard integer \(A_w\) as a directed multigraph (parallel edges distinguished). If \(p_j(w)\) counts primitive cyclic walks of length \(j\) modulo rotation, then \(f(w^m)=\sum_{j\mid m}j p_j(w)\). Hence the determinant reciprocal is \(\prod_{j\ge1}(1-z^j)^{-p_j(w)}\) as a formal series. The nonnegative difference from the honest multiset count consists exactly of terms using a length-\(>1\) primitive walk. If \(f(w)>0\), equality at order \(r\) holds precisely when no such walk has length at most \(r\). Without that hypothesis equality means no nontrivial primitive-walk multiset has total length \(r\). At depth one and width one, \(f(2)=1,\ f(22)=3\), already creating excess at order two. None of these counts take a spatial rotation quotient.

### The relative excess does not go away at large width

In each case with a single primitive cyclic component of \(K_r\), the invariant histogram contains the simple Perron eigenvalue \(\lambda_r\), all other eigenvalues having smaller modulus. For each \(\sigma\), its action fixes the positive Perron eigenline (normalize a positive eigenvector on the component, then use uniqueness). Therefore every twisted trace, including the average, is asymptotic to \(\lambda_r^n\). The labeled collision trace is also asymptotic to \(\lambda_r^n\). But \(U_{r,n}\sim\lambda_r^n/r!\): its highest-degree term is \(f(w)^r/r!\), and all lower moments have strictly smaller rates. Indeed writing \(C_j=\sum_w f(w)^j\), Hölder gives \(C_j\ge C_{j-1}^{j/(j-1)}3^{-n/(j-1)}\) for \(j>2\). The depth-one two-track rate is 4 (the [paired seam](rule30_trit_deep_collision_perron_and_swapped_necklaces_20261211.md)), and applying more steps cannot decrease any collision count; thus \(\lambda_2\ge4>3=\lambda_1\), and the inequality inducts. Moment exponential limits exist for the certified primitive cases; the same argument with upper limit and the displayed inequality bounds lower moments whenever the \(r\)-th rate is known. It follows that
\[
 \frac{U_{r,n}}{H_{r,n}}\longrightarrow \frac1{r!}.
\]
For the four-track primitive cases only one twenty-fourth of the normalized histogram mass is the honest unordered count; the other twenty-three twenty-fourths come from closing permutations. This is not an error in the histogram's spectral radius.

## 2. Common-label configurations in the ordinary tournament edit quotient

Take \(v\) shared vertices, \(m=\binom v2\), and \(r\) tournaments, unordered as a collection with repetition allowed. Relabel vertices **simultaneously** in all tracks. Let \(E\) be the one-arc-flip operator on a labeled tournament. On each joint step flip one arc in each track independently and retain multiplicities (including loops). For \(g\in S_v\) define the signed Walsh polynomial
\[
 W_g(x)=\prod_{O\in \binom{[v]}2/\langle g\rangle}(1+\epsilon_O x^{|O|}),\qquad
 D_g(t)=\sum_{k=0}^m [x^k]W_g(x)(m-2k)^t.
\]
Here \(\epsilon_O\) is the product of the orientation signs along the edge orbit; \(D_g(t)=\operatorname{tr}(g E^t)\) by [the ordinary one-arc spectrum](tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md). The length-\(\ell\) return trace of the weighted common-label quotient is
\[
 \boxed{\quad
 \frac1{v!\,r!}\sum_{g\in S_v}\sum_{\sigma\in S_r}
       \prod_{j\ge1}D_{g^j}(j\ell)^{m_j(\sigma)} .
 \quad}
\]
Average the simultaneous vertex action and the track action, which commute, on \( (E^\ell)^{\otimes r}\), then sew one cycle at a time as above. The appearance of \(g^j\), rather than \(g\), is essential. At \(\ell=0\) this counts joint orbits. At \(r=1\) it recovers the ordinary edit spectrum, and at \(r=0\) the empty configuration has count one. This is not the Hamilton-path reversal metagraph and is not the symmetric power of independently unlabeled A000568 nodes. Already \(v=3,r=2\) gives **9** joint classes, not the 3 unordered pairs of the two individual classes. For \(v=4,r=2\) the comparison is **102** versus 10.

For fixed \(r\ge1\), the number of joint classes at large \(v\), divided by \(2^{rm}/(v!r!)\), is
\[
 1+2\binom v3\,2^{-2r(v-2)}
  +40\binom v6\,2^{-r(4v-14)}
  +24\binom v5\,2^{-r(4v-12)}
  +O_r\!\left(v^{13}2^{-13r(v-1)/3}\right).
\]
For nontrivial track permutation, there are at most \(2^{(r-1)m}\) fixed tuples, since one tournament determines the others around each track cycle. All these terms combined are negligible. For trivial track permutation a vertex permutation with any even cycle fixes no tournament, by the antipodal-edge sign. A 3-cycle loses \(2(v-3)+2\) binary choices; two disjoint 3-cycles lose \(4(v-6)+4+6\) (the last term is across the two triples); a 5-cycle loses \(4(v-5)+8\). Their counts are the displayed coefficients. There are no other support sizes below seven. If an odd-order permutation moves \(s\) vertices, all moved edge orbits have length at least three and the only fixed edges have both endpoints fixed. Its loss is thus at least \(s(2v-s-1)/3\). Sum \(v^s\) times the exponential loss. For \(7\le s\le12\) the loss grows at least as \(14v/3-O(1)\), and for \(s\ge13\) the bound \(s(v-1)/3\) makes the tail geometric. This proves the error term. Common vertex symmetries, not track permutations, supply the first three corrections.

## Exact replay

For the trit side, compute the literal weighted histogram matrix and compare to all repetition-power products, at depths 1–3 and widths 1–4. The triples output are (histogram trace, honest unordered count, labeled collision count). For the tournament side, independently enumerate common-vertex orbits, then enumerate all actual simultaneous edit returns, and compare against the signed formula at lengths 0, 1 and 2 for \((v,r)=(3,2),(3,3),(4,2)\).

```js
const perms=x=>x.length?x.flatMap((v,i)=>perms(x.filter((_,j)=>j!==i)).map(a=>[v,...a])):[[]];
function cyc(p){let z=[],seen=new Set;for(let i=0;i<p.length;i++)if(!seen.has(i)){let j=i,l=0;do{seen.add(j);l++;j=p[j];}while(j!==i);z.push(l);}return z;}
function mul(A,B){const n=A.length,C=A.map(r=>r.map(()=>0n));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i][j])for(let k=0;k<n;k++)if(B[j][k])C[i][k]+=A[i][j]*B[j][k];return C;}
const I=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
const tr=A=>A.reduce((s,r,i)=>s+r[i],0n);
function vecs(d,r,lo=0){if(!r)return [[]];return Array.from({length:d-lo},(_,i)=>i+lo).flatMap(z=>vecs(d,r-1,z).map(v=>[z,...v]));}
function M(d){let n=2**d;return [0,1,2].map(a=>Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>{let C=+(a===2),E=+(a!==0),b=j=>j?x>>(j-1)&1:C,c=j=>y>>(j-1)&1;
if((C|b(1))!==E)return 0n;for(let j=1;j<d;j++)if((b(j-1)^c(j))!==(b(j)|b(j+1)))return 0n;return BigInt(b(d)<=(b(d-1)^c(d)));}))); }
const choose=(a,k)=>Array.from({length:k},(_,i)=>BigInt(i+1)).reduce((p,i)=>p*(a+i-1n)/i,1n);
function trit(d,r){
 const m=M(d),q=m[0].length,states=vecs(q,r),id=new Map(states.map((x,i)=>[String(x),i])),H=states.map(()=>states.map(()=>0n));
 for(let i=0;i<states.length;i++)for(const A of m){
  const slots=states[i].map(x=>A[x].flatMap((e,y)=>e?[y]:[]));
  function add(z){if(z.length===r){H[i][id.get(String(z.slice().sort((a,b)=>a-b)))]++;return;}for(const y of slots[z.length])add(z.concat(y));}
  add([]);
 }
 const ps=perms(Array.from({length:r},(_,i)=>i)).map(cyc);
 const alpha=Array.from({length:5},()=>0n),beta=alpha.slice(),gamma=alpha.slice();
 function walk(a,n){if(n){let t=[0n];let p=I(q);for(let j=1;j<=r;j++){p=mul(p,a);t.push(tr(p));}
   alpha[n]+=ps.reduce((s,c)=>s+c.reduce((u,j)=>u*t[j],1n),0n);
   beta[n]+=choose(t[1],r);gamma[n]+=t[1]**BigInt(r);
 }if(n<4)for(const b of m)walk(mul(a,b),n+1);}
 walk(I(q),0);
 let P=I(H.length);const table=[];for(let n=1;n<=4;n++){P=mul(P,H);if(tr(P)*BigInt(ps.length)!==alpha[n]||tr(P)<beta[n])throw Error('histogram');table.push([String(tr(P)),String(beta[n]),String(gamma[n])]);}
 return table;
}
function tournament(n,r){
 const edge=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edge.push([i,j]);
 const m=edge.length,v=2**m,states=vecs(v,r),G=perms(Array.from({length:n},(_,i)=>i)),R=perms(Array.from({length:r},(_,i)=>i)).map(cyc);
 const map=p=>Array.from({length:v},(_,x)=>edge.reduce((s,[a,b],k)=>{let u=p[a],w=p[b],j=edge.findIndex(([i,l])=>i===Math.min(u,w)&&l===Math.max(u,w));return s|(((x>>k&1)^(u>w))<<j);},0));
 const maps=G.map(map),id=new Map(states.map((w,i)=>[String(w),i])),oid=[],rep=[];
 const loc=w=>id.get(String(w.sort((a,b)=>a-b)));
 for(let i=0;i<states.length;i++){
  let z=Math.min(...maps.map(g=>loc(states[i].map(x=>g[x]))));
  oid[i]=z;if(z===i)rep.push(i);
 }
 const A=I(v).map((row,x)=>row.map((_,y)=>BigInt((x^y)!==0&&((x^y)&((x^y)-1))===0)));
 const A2=mul(A,A);
 let tab=[];
 for(let ell=0;ell<=2;ell++){
  let direct=0n;
  const P=[I(v),A,A2][ell];
  for(const i of rep){
   const a=states[i];
   function go(w,count){
    if(w.length===r){if(oid[loc(w)]===i)direct+=count;return;}
    P[a[w.length]].forEach((t,y)=>{if(t)go(w.concat(y),count*t);});
   }
   go([],1n);
  }
  // Signed edge-cycle Walsh trace for a vertex power.
  const power=(p,k)=>{let q=p.map((_,i)=>i);while(k--)q=q.map(i=>p[i]);return q;};
  function character(p,e){
   const pe=edge.map(([i,j])=>edge.findIndex(([a,b])=>a===Math.min(p[i],p[j])&&b===Math.max(p[i],p[j])));
   const seen=new Set;let z=Array(m+1).fill(0n);z[0]=1n;
   for(let i=0;i<m;i++)if(!seen.has(i)){let j=i,l=0,s=1n;do{const [a,b]=edge[j];if(p[a]>p[b])s=-s;seen.add(j);l++;j=pe[j];}while(j!==i);
    for(let k=m;k>=l;k--)z[k]+=s*z[k-l];
   }
   return z.reduce((sum,b,k)=>sum+b*BigInt(m-2*k)**BigInt(e),0n);
  }
  let q=0n;for(const p of G)for(const c of R)q+=c.reduce((s,j)=>s*character(power(p,j),ell*j),1n);
  if(q!==direct*BigInt(G.length*R.length))throw Error('tournament '+[n,r,ell,q,direct]);
  tab.push(String(direct));
 }
 return tab;
}
console.log({trit:[trit(1,2),trit(2,3),trit(3,2)],tournament:[tournament(3,2),tournament(3,3),tournament(4,2)]});
```
