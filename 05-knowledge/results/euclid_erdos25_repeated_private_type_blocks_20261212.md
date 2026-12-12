# Erdős #25: unbounded repetitions of coprime private types

Consider distinct moduli \(dq\) whose assigned residue is removed only at integers \(n\ge dq\). The distinct nonunit private **values** \(q\) are pairwise coprime and coprime to every core \(d\), but any one such value can be used on infinitely many different cores. Write \(D_q\) for those cores. Assume
\[
 \rho(M)=\sup_{q>1}\sum_{\substack{d\in D_q\\d>M}}\frac1d
       =o(1/\log M),\qquad
 \sum_{d\in D_1}1/d<\infty .
\]
Then the survivor set has natural density equal to its unactivated profinite Haar mass, for arbitrary residues. A single-use private value meets the tail condition automatically. Another example is completely arbitrary reuse and crossing among cores smooth over a fixed finite set of primes, since their reciprocal tail is \(O(M^{-1/2})\).

This extends [Erdős's arbitrary-core theorem](https://github.com/eliottcassidy2000/math/commit/c4b283227c1a771dbebbfaa9f4ccf74ba5f98831) past finite private coloring. One must first take the union of forbidden private residues within each private value; summing raw hits there cannot give the right profinite product.

## Type product and tail cap

Let \(z\) be an address in the profinite shared-core space. For each private value \(q\), put \(U_q(z)\subseteq\mathbf Z/q\mathbf Z\) equal to the set of residues forbidden by at least one rule of that value whose core condition holds at \(z\); set \(u_q(z)=|U_q(z)|/q\). This works for \(q=1\) as well. Enumerate the distinct types, take \(B_K\) to be the delayed survivor for the first \(K\) types (including *all* their cores), and write
\[
 F_K(z)=\prod_{\text{first }K}(1-u_q(z)),\quad
 W_K(z)=\sum_{\text{later }q}u_q(z).
\]
For finitely many types, truncate the cores at \(L\). The survivors of those finitely many rules have density given by CRT and the corresponding truncated product \(F_{K,L}\). The omitted delayed population has upper density at most \(\sum_{\text{first }K}\sum_{d>L}(dq)^{-1}\), since a delayed class has at most \(X/(dq)\) hits up through \(X\). This tends to zero at fixed \(K\). Thus \(B_K\) has natural density \(\int F_K\). The unactivated Haar survivor mass is \(\int F_\infty\) by monotone limiting of the CRT rectangles.

We prove
\[
 \overline d(B_K\setminus A)\ \le\ \int F_K(z)\min(1,W_K(z))\,dz ,
\]
where \(A\) is the full delayed survivor. Let \(M=\lfloor\sqrt{\log X}\rfloor\). Mertens's prime-reciprocal theorem, as in the cited arbitrary-core argument, gives \(\sum_{q\le X}1/q=O(\log\log X)\), using the distinct least prime factors of composite private values to bound their summable contribution. Thus all large-core actual hits cost \(X\,O(\log\log X)\rho(M)+o(X)=o(X)\), including the separate unit-private tail. The reciprocal core mass for a nonunit type is uniformly bounded, say by \(C\): below any fixed sufficiently large cutoff it is bounded by a finite harmonic sum, and above by \(\rho\). For fixed \(\eta>0\), types \(q>X^{1-\eta}\) therefore cost at most \(CX(-\log(1-\eta)+o(1))\). In this estimate composite private values again have vanishing reciprocal tail, and the prime part is bounded by the corresponding prime interval.

Keep the first \(K\) types truncated at a fixed \(L\) for an upper bound on \(B_K\). For sufficiently large \(X\) their tested cores divide \(D_X=\operatorname{lcm}\{d\le M:d\text{ occurs as a core}\}\le M!=X^{o(1)}\). By construction the shared period is coprime to every nonunit private value. The prefix private period \(Q_K\) is fixed. On a shared address \(z\bmod D_X\), the truncated prefix allows \(Q_K F_{K,L}(z)\) residues modulo \(Q_K\). Each retained later type has at most \(M\) distinct forbidden private residues at that address, since there is at most one modulus for each pair \((d,q)\). Counting one congruence at a time by CRT and then capping at the whole prefix population gives main term
\[
 (X/D_X)F_{K,L}(z)\min\left(1,\sum_{q\ \mathrm{retained}}u_{q,X}(z)\right),
\]
with \(u_{q,X}\) the fraction forbidden by retained rules. We may ignore delays in this upper bound on retained hits; ignoring the finitely many delays in the prefix adds only an \(O_{K,L}(1)\) discrepancy in total. Summed endpoint errors are
\[
 O\!\left(D_X Q_K(1+M(X^{1-\eta}+1))\right)=o(X).
\]
The main term is bounded, after averaging over the shared addresses, by the Haar integral with \(F_{K,L}\min(1,W_K)\). First take the upper limit in \(X\), then \(\eta\downarrow0\) and \(L\uparrow\infty\), proving the tail cap.

Finally, at addresses where \(\sum u_q\) converges, \(W_K\to0\). Where it diverges the product \(F_K\to0\). Dominated convergence sends the cap to zero, proving \(d(A)=\int F_\infty\).

## Separation from finite private coloring

For every prime \(q\ge5\) take every core \(d=2^u3^v\) with \(u,v\ge1\), with residue \(0\bmod d\) and \(1\bmod q\). This family satisfies the uniform tail bound and has density \(5/6\): only multiples of 6 can be removed, and on that fiber the \(d=6\) rules already have Haar survival zero. In fact no finite private coloring from the earlier theorem can handle the moduli, even allowing refactorization inside each color. In a color, a nonunit private factor containing 2 or 3 can occur in at most two moduli altogether by private coprimality. Apart from these finitely many exceptions, each prime \(q\ge5\) can contribute a nonunit private factor at most once per color. With \(c\) colors this leaves, for every sufficiently unexceptional \(q\), all but at most \(c\) cores in the unit-private part. The reciprocal sum of those cores is bounded below by a positive constant independent of \(q\) (remove the \(c\) largest reciprocals), so the combined unit-private sum diverges. At least one color violates its required summability. The unrestricted Erdős question remains open.

## Integer check

The replay checks 288 finite fiber products, including 16 duplicate assignments collapsed by the type union, and 12,960 arithmetic tail caps with crossing cores and repeated private factors.

```js
const range=n=>Array.from({length:n},(_,i)=>i);
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(a,b)=>(a%b+b)%b;
let checks=0,duplicates=0,periodChecks=0;
const base=[[2,1],[9,1],[4,5],[6,5],[9,5],[3,7],[4,7],[12,7],[6,11],[9,11],[12,11],[18,11]];
for(let s=0;s<8;s++){
 const R=base.map(([d,q],i)=>({d,q,a:mod(7*s+3*d+i,q*d)}));
 const D=R.reduce((v,r)=>lcm(v,r.d),1),Q=5*7*11;
 const U=(z,q,rows)=>new Set(rows.filter(r=>r.q===q&&!mod(z-r.a,r.d)).map(r=>mod(r.a,q)));
 for(const z of range(D)){
  const us=[1,5,7,11].map(q=>U(z,q,R));
  const literal=range(Q).filter(t=>R.every(r=>mod(z-r.a,r.d)||mod(t-r.a,r.q))).length;
  if(literal*1!==us.reduce((v,u,i)=>v*([1,5,7,11][i]-u.size),1))throw Error("product");
  duplicates+=R.filter(r=>!mod(z-r.a,r.d)).length-us.reduce((v,u)=>v+u.size,0);
  periodChecks++;
 }
 for(const pre of [[1],[1,5],[5,11]])for(const M of [4,12,36])for(const X of [23,97,249,781,1807]){
  const lead=R.filter(r=>pre.includes(r.q)),S=pre.reduce((a,b)=>a*b,1);
  const tail=R.filter(r=>!pre.includes(r.q)&&r.d<=M&&r.d*r.q<=X);
  const hits=range(D).map(()=>0),qset=[...new Set(tail.map(r=>r.q))],L=qset.reduce((a,b)=>a*b,1);
  for(let n=1;n<=X;n++)if(lead.every(r=>mod(n-r.a,r.d*r.q))&&tail.some(r=>n>=r.d*r.q&&!mod(n-r.a,r.d*r.q)))hits[n%D]++;
  for(const z of range(D)){
   const valid=range(S).filter(t=>lead.every(r=>mod(z-r.a,r.d)||mod(t-r.a,r.q))).length;
   const sets=qset.map(q=>U(z,q,tail));const cap=Math.min(L,sets.reduce((a,u,i)=>a+u.size*(L/qset[i]),0));
   const err=S*Math.max(1,sets.reduce((a,u)=>a+u.size,0));
   if(D*S*L*(hits[z]-err)>X*valid*cap)throw Error("cap");
   checks++;
  }
 }
}
console.log({periodChecks,duplicates,checks});
```
