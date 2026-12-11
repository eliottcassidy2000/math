# Sharp Frobenius boundary bounds for progression-free 7-power torsion

**PROVED for the \(37\)-fiber of [the level-11 curve \(11.a2\)](https://www.lmfdb.org/EllipticCurve/Q/11/a/2), with marked Frobenius.** This gives a quantitative replacement for exact Frobenius invariance in the [orbit progression theorem](https://github.com/eliottcassidy2000/math/commit/63ae7d5311698ab51d57d44ebaf688840e845eb3). It does not prove Roth for arbitrary subsets by Frobenius, construct an absolute shtuka, or assert a new unmarked tournament invariant.

Write \(G=F^e\) on \(E[7^r]\), \(s=1+v_7(e)\), and
\[
 K=E[7^{\min(r,s)}],\qquad \partial A=|A\triangle GA|.
\]
Assume \(r>s\) and put \(\tau_{\max}=3\) if \(3\nmid e\) and \(1\) otherwise. The **optimal** constant bounding the mass outside the bounded-depth core of any three-term-progression-free set is
\[
 |A\setminus K|\le C_{r,e}\partial A,\qquad
 C_{r,e}=\tau_{\max}7^{\max\{0,\lceil r/2\rceil-s\}}.
 \tag{1}
\]
In fact, the number of pairs (center, nonzero ordered step) of progressions contained in \(A\) is at least \(2(|A\setminus K|-C_{r,e}\partial A)_+\). For \(e=1\), \(r\ge2\), the previously proved invariant maximum 10 gives the robust consequence
\[
 |A|\le 10+3\cdot7^{\max(0,\lceil r/2\rceil-1)}\,\partial A
 \tag{2}
\]
for every AP-free \(A\). These constants price the *marked generator*, not just the orbit quotient.

## 1. An additive step after a marked wait

Use the prior orbit theorem with deeper coordinate order exponent \(n\), shallower exponent \(m\), and
\[
 h=\max(s,\lceil m/2\rceil),\qquad h'=\max(s,\lceil n/2\rceil).
\]
An orbit has tame phase count \(\tau=3\) if the second coordinate is nonzero and \(3\nmid e\), and \(\tau=1\) otherwise. For \(n>s\) it has length \(\tau7^{n-s}\). All APs inside it lie in single fibers of time modulo
\[
 M=\tau7^{h-s}.
\]
Equivalently, the fibers are the \(G^M\)-orbits, each identified additively with a cyclic affine coset of size \(7^{n-h}\). This is the previously established separation of tame phases and the congruence of the principal multiplier modulo \(7^h\); it does not say that the time coordinate on the affine coset is additive.

Set \(D=\tau7^{h'-s}\). The eigenvalues \(\alpha,\beta\) of \(T^2-3T+37\) at 7 satisfy \(v_7(\alpha^3-1)=v_7(\beta^3-1)=1\), by their respective lifts 36 and 16 modulo 49. The tame order of \(\alpha\) is one, that of \(\beta\) is three. Thus on every nonzero coordinate used by this orbit the multiplier of \(G^D\) is \(1\bmod7^{h'}\), with difference of valuation exactly \(h'\). The possibly absent second coordinate is immaterial if its tame factor was not removed. Since \(2h'\ge n\), the square of \(G^D-1\) annihilates the orbit points. Therefore for any \(x\) in the orbit, \(G^{-D}x,x,G^D x\) form an additive progression. It is nontrivial: \(h'<n\), and its deeper step has order at least seven.

Write \(A_O=A\cap O\), \(\partial_O=|A_O\triangle GA_O|\). Telescoping the symmetric differences yields \(|A_O\setminus G^{\pm D}A_O|\le D\partial_O/2\): the two sets have equal cardinality and \(|A_O\triangle G^{\pm D}A_O|\le D\partial_O\). At least \((|A_O|-D\partial_O)_+\) centers thus have both prescribed endpoints in \(A_O\). The two signed steps are distinct. Sum over the orbits with \(n>s\) and use \(D\le C_{r,e}\) to prove the asserted bound.

To show sharpness in (1), take a point whose two coordinates have exact order \(7^r\). Then \(M=D=C_{r,e}\) and each time residue modulo \(D\) is an affine coset disjoint from the other time residues for purposes of APs. The consecutive \(2D\) times from 0 through \(2D-1\) form an AP-free set: each residue receives exactly two points, and no AP crosses residues. The orbit length is at least \(7D\), so the set has precisely two boundary transitions. All its points are outside \(K\). Equality holds.

For (2), take the union \(B\subseteq A\cap K\) of the complete orbits contained there. This union is AP-free and invariant, so at base degree \(|B|\le10\). Any incomplete nonempty core orbit loses at most two points when dropped and has at least two boundary transitions, since the action on the core has order dividing three. Consequently \(|A\cap K|\le10+\sum_{O\subseteq K}\partial_O\). Combine with (1), charging core and noncore boundaries separately. More generally this bounds the distance to an invariant AP-free subset by \(C_{r,e}\partial A\).

## 2. Exact single-orbit boundary profile

The whole size/boundary tradeoff reduces to one fiber, not just its first breakpoint. On an active orbit \(O\), write its time as \(j+Mt\), \(0\le j<M\), \(t\in\mathbb Z/7^{n-h}\). Let \(\mathcal H\) be the 3-uniform hypergraph on the latter cyclic time coordinate in which a triple is an edge if its three orbit points on the fiber \(j=0\) form an additive progression in some order. Each other fiber has the same \(\mathcal H\), as \(G^j\) is additive. If \(\rho_{\mathcal H}(b)\) is the largest size of an independent set in \(\mathcal H\) with at most \(b\) cyclic occupied runs, then
\[
 \max_{\substack{A\subseteq O\text{ AP-free}\\ |A\triangle GA|\le2b}}|A|
 = M\,\rho_{\mathcal H}(b).
 \tag{3}
\]
Take an integer \(b\ge0\). The orbit is active, so the whole time cycle is not AP-free. A run on the full circle meets each fiber in one cyclic interval or the empty set, so sampling cannot increase its run count. This proves the upper bound. Conversely copy the same optimal quotient word to all \(M\) fibers, replacing each quotient bit by its constant block of \(M\) bits. This preserves the number of runs and attains the bound. The proof also records what the quotient keeps: the \(G^M\) generator in time order plus the residue fibers; forgetting the generator can preserve the abstract hypergraph without preserving runs.

In the deeper coordinate of order \(7^n\), let \(g\) be the scalar for \(G^M\). Then \(v_7(g-1)=h\), and a triple in \(\mathcal H\) is read exactly by the one-coordinate midpoint congruence on \(g^t\bmod7^n\). Indeed the deeper coordinate is an affine parametrization of the entire fiber, so that coordinate detects addition there. If \(n\le2h\), \(g^t\equiv1+t(g-1)\bmod7^n\); then \(\mathcal H\) is the ordinary cyclic three-term-progression hypergraph on \(\mathbb Z/7^{n-h}\). Beyond that range the chronological labels need not respect addition.

## 3. When the first breakpoint is a symmetric time triple

Let \(q_0=7^{\max(0,\lceil n/2\rceil-h)}\). Let \(W\) be the least span of a cyclic time interval containing an edge of \(\mathcal H\); an interval of span \(w\) consists of \(w+1\) consecutive positions. Translation invariance of \(\mathcal H\) makes \(\rho_{\mathcal H}(1)=W\). The smallest possible run causing a progression on the full orbit therefore has \(MW+1\) positions. In the one-fiber coordinate,
\[
 \min\{2q_0,\lceil7^h/2\rceil\}\le W\le2q_0,
 \qquad W=2q_0\ \text{if }n\le4h-2.
 \tag{4}
\]
The upper bound uses the times \(0,q_0,2q_0\) in the fiber, from the argument of §1. If \(n\le2h\), the lower bound is just distinctness and \(q_0=1\). Otherwise consider any edge inside a time interval of span \(w<\lceil7^h/2\rceil\). Reducing its midpoint congruence modulo \(7^{2h}\) makes \(g^t\) linear in \(t\). The sum of its two endpoint indices minus twice its center index consequently vanishes modulo \(7^h\); its ordinary absolute value is at most \(2w<7^h\), so it vanishes as an integer. Thus the midpoint in time is the actual additive center for an edge this short. Writing the endpoint time offsets as \(k,-k\), the deeper midpoint defect is
\[
 g^k+g^{-k}-2=(g^k-1)^2/g^k.
\]
Its valuation is \(2(h+v_7(k))\), forcing \(q_0\mid k\). Such a span is at least \(2q_0\). When \(n\le4h-2\), \(q_0\le7^{h-1}\), placing the upper span safely within the range just proved.

The chronology can depart from this simple rule. For \(e=3\), \(n=3,m=0\), each of the two eigenaxes has the same \(s,h,\tau\), but the first spans are **6** on the \(\alpha\)-axis and **4** on the \(\beta\)-axis. On the \(\alpha\)-axis with \(n=5,m=0,e=3\), the first span is still **6**, not the first symmetric span **98**: the times \(0,5,6\) give an edge with center at the last time. These are exact finite values, not an asymptotic statement for unbalanced depths. Determining the growth of this asymmetric chronology in the deepest unbalanced fibers is a separate open test.

## Exact replay

The first loop compares the case split and the two marked eigenaxes across depths and extension powers. The second builds actual two-coordinate orbit APs, then exhausts binary masks at lengths seven and 21 to check the full budget profile. A finite replay is not used to justify (1)–(4).

~~~js
const mod=(x,q)=>((x%q)+q)%q;
const val=x=>{let a=0;for(;x%7===0;x/=7)a++;return a};
function roots(q){let A=1,B=2;for(let k=7;k<q;k*=7)for(const j of [0,1]){
 const u=j?B:A;
 const v=Array.from({length:7},(_,i)=>u+k*i).find(t=>(BigInt(t)*BigInt(t)-3n*BigInt(t)+37n)%BigInt(k*7)===0n);
 if(j)B=v;else A=v;
}return [A,B]}
const pow=(x,p,q)=>{let a=1;for(;p;p=Math.floor(p/2),x=x*x%q)if(p&1)a=a*x%q;return a};
function first(q,g,Q){
 const R=Array.from({length:2*Q+1},(_,t)=>pow(g,t,q));
 for(let b=2;b<=2*Q;b++)for(let a=1;a<b;a++){
  const z=[1+R[b]-2*R[a], R[a]+R[b]-2, 1+R[a]-2*R[b]].findIndex(x=>x%q===0);
  if(z>=0)return [b,a,z];
 }
 throw Error("no first triple");
}
const assert=t=>{if(!t)throw Error("check failed")};
let clocks=0,exactRange=0,words=0,valid=0,profiles=0,triples=0;
for(let n=2;n<=8;n++)for(let h=1;h<n;h++)for(let e of [1,2,3,7,14,21]){
 const s=1+val(e);if(h<s)continue;
 const q=7**n,H=7**h,Q=7**Math.max(0,Math.ceil(n/2)-h);
 for(const [j,a] of roots(q).entries()){
  const tame=j&&e%3?3:1, G=pow(a,e*tame*7**(h-s),q);
  const [b,k,m]=first(q,G,Q);
  assert(b<=2*Q&&b>=Math.min(2*Q,Math.ceil(H/2)));
  if(n<=4*h-2){assert(b===2*Q);exactRange++}
  if(e===3&&h===1&&j===0&&n===5)assert(b===6&&k===5&&m===2);
  if(e===3&&h===1&&j===1&&n===3)assert(b===4&&k===1&&m===2);
  clocks++;
 }
}
function runs(M,L){let r=0;for(let j=0;j<L;j++)r+=((M>>j&1)&&!(M>>((j+1)%L)&1))?1:0;return r}
function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
for(const [i,j,e] of [[2,0,1],[0,2,1],[2,2,1],[2,2,3],[3,3,7],[1,3,7]]){
 const n=Math.max(i,j),q=7**n,s=1+val(e), [a,b]=roots(q).map(t=>pow(t,e,q));
 let x=i?7**(n-i):0,y=j?7**(n-j):0;const P=[],x0=x,y0=y;
 do{P.push([x,y]);x=a*x%q;y=b*y%q}while(x!==x0||y!==y0);
 const L=P.length, h=Math.max(s,Math.ceil(Math.min(i,j)/2)), M=L/7**(n-h);
 assert(L<=21&&Number.isInteger(M));
 const AP=new Set(), loc=new Set();
 for(let k=0;k<L;k++)for(let v=0;v<L;v++)if(v!==k)for(let w=v+1;w<L;w++)if(w!==k&&
  (P[v][0]+P[w][0]-2*P[k][0])%q===0&&(P[v][1]+P[w][1]-2*P[k][1])%q===0){
   assert(v%M===k%M&&w%M===k%M);AP.add((1<<k)|(1<<v)|(1<<w));
   if(k%M===0)loc.add((1<<(k/M))|(1<<(v/M))|(1<<(w/M)));
 }
 assert(AP.size===M*loc.size);triples+=AP.size;
 const good=new Uint8Array(128), f=Array(8).fill(0), F=Array(L+1).fill(0);
 for(let mask=0;mask<128;mask++)if([...loc].every(t=>(mask&t)!==t)){good[mask]=1;f[runs(mask,7)]=Math.max(f[runs(mask,7)],pop(mask))}
 for(let mask=0;mask<(1<<L);mask++){
  words++;let yes=true;
  for(let j=0;j<M&&yes;j++){
   let section=0;for(let k=0;k<7;k++)section|=(mask>>(j+k*M)&1)<<k;
   yes=!!good[section];
  }
  if(!yes)continue;valid++;
  const z=runs(mask,L);F[z]=Math.max(F[z],pop(mask));
 }
 for(let r=0;r<=L;r++){
  const U=Math.max(...F.slice(0,r+1)), V=M*Math.max(...f.slice(0,r+1));
  assert(U===V);profiles++;
 }
 assert(F[1]===2*M);
}
console.log({clocks,exactRange,words,valid,profiles,triples});
~~~

Recorded: 294 one-fiber clocks, 234 in the exact-span range, 294 distinct actual orbit triples across six examples, 8388864 binary words, 318114 AP-free words, and 104 checks of whole boundary profiles.
