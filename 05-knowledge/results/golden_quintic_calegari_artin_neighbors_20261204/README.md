# The golden quintic and Calegari's S5 theorem: arithmetic neighbors, tournament packets, and imbalance

The two attachments are [Calegari, *The Artin Conjecture for Some S5-Extensions*](https://arxiv.org/abs/1112.1152) and [Bilokon, *Imbalance Prime Sieving*](https://arxiv.org/abs/2507.16821). We use the [published form of Calegari's theorem](https://www.math.uchicago.edu/~fcale/papers/S5.pdf). The golden example is the existing \(f_0(X)=D_5(X)-3=X^5-5X^3+5X-3\) in [the golden quintic notes](../golden_quintic_recursive_colors_20261203/QUINTIC.md). These results concern Artin holomorphy/automorphy and the information carried by prime packets, not a proof of GRH.

## 1. One changed coefficient gives a genuine Calegari example

The splitting field of \(f_0\) is \(M_0=\mathbb Q(\zeta_5,(\varphi^2)^{1/5})\) with group \(H=C_5\rtimes C_4\). The four-dimensional augmentation representation \(V\) on the roots is \(\operatorname{Ind}_{C_5}^{H}\chi\) for a nontrivial order-five character. Thus Artin formalism gives precisely its Hecke L-function over \(\mathbb Q(\zeta_5)\); Hecke's holomorphy, or cyclic automorphic induction for its automorphic realization, already handles this representation. Calegari's theorem is not needed for this solvable case. The golden field is ramified at 5.

Now take
\[
f_1(X)=D_5(X)+X-3=X^5-5X^3+6X-3.
\]
Over \(\mathbb F_2\) its reduction \(X^5+X^3+1\) has no root and is not divisible by the only monic irreducible quadratic \(X^2+X+1\), hence is irreducible. Over \(\mathbb F_{43}\) it is \((X-13)(X-39)(X-40)(X^2+6X+24)\), with the quadratic irreducible and the factorization squarefree. Consequently its group contains a 5-cycle and a transposition and is \(S_5\): the five cyclic conjugates of any transposition form the edges of a connected 5-cycle (with one of the two possible step sizes), whose edge transpositions generate \(S_5\).

In fact \(D_5(X)+uX-3\) has exactly one real root for every real \(0\le u\le1\). Use \(D_5(2\cos\theta)=2\cos5\theta\), with derivative nonnegative for \(X\ge\varphi=2\cos(\pi/5)\). On \([0,1]\), \(D_5(X)+uX<3\) (possible equality from the bound would require \(X=1\), where \(D_5(1)=1\)). On \([1,\varphi]\), \(D_5\) decreases from 1 to \(-2\) and the sum is at most \(1+\varphi<3\). For negative \(X\), oddness and \(D_5(X)+uX\ge-2\) when \(X\ge0\) show the same bound from above. For \(X\ge\varphi\) it increases to infinity. Hence complex conjugation acts as a double transposition. Finally mod 5, translation by the root 4 gives \(Y^5+Y=Y(Y^2+2)(Y^2+3)\), with two distinct irreducible quadratics. Thus 5 is unramified and \(\operatorname{Frob}_5\) is another double transposition. This is precisely the local hypothesis in Calegari's Theorem 1.1. It proves automorphy for the irreducibles in dimensions four and six of this field. For the degree-five irreducibles the unconditional assertion is only an agreement at density one; full automorphy in Calegari's argument needs the extra real-axis nonvanishing condition. We do not claim it here.

The mechanism genuinely changes from monomial induction to an icosahedral argument. Calegari uses the exceptional \(\operatorname{PGL}_2(\mathbb F_5)\simeq S_5\), a two-dimensional lift over the real sign-quadratic subfield, [Sasaki's modularity theorem](https://ems.press/content/serial-article-files/26199), and Ramakrishnan's Asai (tensor-induction) transfer for the four-dimensional representation. \(\wedge^2\) gives the related degree-six representation. Calegari's discriminant-1609 example uses a separate calculation by Booker for the extra real nonvanishing. It is not a GRH theorem over all heights, nor does it transfer one to the golden field.

## 2. Any finite golden prime packet has a nonsolvable automorphic double

**Theorem.** For every finite set \(S\) of primes excluding 5, there are \(S_5\) quintics arbitrarily close to \(f_0\) after scaling, with identical Euler polynomials for the four-dimensional root augmentation at every \(p\in S\), and satisfying Calegari's hypotheses above. Only the linear coefficient need move in the rescaled polynomial.

Choose auxiliary primes \(q,r\) outside \(S\cup\{5\}\) where \(f_1\) has respectively a five-cycle and a transposition; they exist by Chebotarev applied to the already certified \(S_5\) field of \(f_1\). Put \(Q=5qr\prod_{p\in S}p\). Use CRT to take \(0<B<Q\), with \(B\equiv0\pmod p\) for \(p\in S\) and \(B\equiv1\pmod{5qr}\). Let \(m\equiv1\pmod Q\) grow and put
\[
 G_m(X)=X^5-5m^2 X^3+(5m^4+B)X-3m^5.
\]
It reduces to \(f_0\) at \(S\) and to \(f_1\) at \(5,q,r\), so the Frobenius factors asserted above are preserved and \(S_5\) is forced. On scaling, \(m^{-5}G_m(mX)=f_0(X)+(B/m^4)X\); the signature proof applies for large \(m\). For the first 25 primes except 5, one exact example has \(q=223,r=127\) and
\[
m=65295990306901027307432605914582663658471,\quad
B=4363979042156077274372671744469547889296.
\]
The replay checks irreducibility at 223 and type \(2,1,1,1\) at 127. At infinity, both augmentations have two \(+1\) and two \(-1\) eigenvalues for complex conjugation and the same gamma factors. At 5 they necessarily differ: the golden augmentation has local polynomial 1 (the quintic is totally ramified), while the deformation has \((1-z^2)^2\). Their global conductors and zeros are not matched.

**Quantified limit of any finite match.** The splitting fields are linearly disjoint. The only possible nontrivial common quotient is of order two, since the only proper nontrivial quotient of \(S_5\) is \(C_2\). The golden quadratic subfield is \(\mathbb Q(\sqrt5)\), ramified at 5, whereas the \(S_5\) field is unramified there. Therefore Frobenius classes are independent over rational primes in the Chebotarev sense. Counting permutations, the density of matching full local Euler polynomials is exactly
\[
 \frac{1\cdot1+4\cdot24+5\cdot15+10\cdot30}{20\cdot120}
 =\frac{59}{300}.
\]
The four terms are identity, five-cycle, double transposition and four-cycle. The density matching only the first trace is \(71/200\), strictly greater; the mean squared first-trace difference over primes is 2 by orthogonality and independence. Thus arbitrary finite agreement of genuine Artin factors (including all prime powers at those primes) coexists with eventual disagreement at density \(241/300\). It also implies infinitely many distinct \(S_5\) splitting fields occur: for any finite list pick one mismatching good prime per field, then prescribe those primes. This is a concrete arithmetic limit on reconstructing global data from a finite packet; it makes no assertion about equality or non-equality of critical-line behavior.

## 3. Two different six-point spaces and the Petersen ten

There are six Sylow-five subgroups of \(S_5\). The stabilizer of the golden five-cycle in this action is exactly \(H\). Each subgroup preserves four tournaments: choose one signed difference in each inverse pair in its cyclic labeling. In such a tournament the stabilizer has order five. In fact a tournament automorphism group has odd order, and an odd-order subgroup of \(S_5\) containing \(C_5\) would have order five or fifteen; at order fifteen the Sylow-five is normal, impossible inside a normalizer of order twenty. So the six packets of four are disjoint: 24 labeled tournaments, and **120** if a root is also marked. On the marked packets the \(S_5\)-action is regular. The original four golden tournament phases are just one fiber of this six-packet action.

Let \(W\) be the five-dimensional augmentation of the six-packet permutation representation, and \(V_S\) the four-dimensional root augmentation on \(S_5\). The golden subgroup \(H\) fixes one packet and acts transitively on the other five: a nonidentity element of its \(C_5\) cannot normalize any other Sylow-five. The action on these five has the same augmentation \(V\). Thus
\[
 V_S|_H=V,\qquad W|_H=1\oplus V,\qquad (W\otimes\operatorname{sgn})|_H=\eta\oplus V.
\]
Here \(\eta=\psi^2\), with \(\psi\) a quartic character of \(H/C_5\); under the golden field map \(\psi,\bar\psi\) are the two quartic Dirichlet characters modulo 5. The induced \(V\) is unchanged by twisting by these quotient characters. The six Sylow normalizer permutation character has trace 0 on a transposition, so \(W\) is the sign twist of Calegari's \(\rho_5\) in his notation. On \(H\) the exact identities
\[
 \wedge^2 V=V\oplus\psi\oplus\bar\psi,\qquad
 \operatorname{Sym}^2 V=2V\oplus1\oplus\eta
\]
follow by taking the four nontrivial \(C_5\) characters as a basis. In the exterior square, the two zero-sum pairs are advanced by a quarter turn by the unit multiplier \(2\), giving eigenvalues \(i,-i\); in the symmetric square the two zero-sum pairs swap without a sign. These identities factor the corresponding Artin L-functions at every place by Artin formalism. In particular the golden tensor square decomposes into three golden factors and four abelian factors, not a new irreducible \(S_5\) transfer.

A **different six** appears on reducing the root augmentation modulo two. Let \(V_2=\{x\in\mathbb F_2^5:\sum x_i=0\}\), with \(B(x,y)=x\cdot y\), nondegenerate alternating, and \(q(x)=\operatorname{wt}(x)/2\bmod2\). The form \(q\) refines \(B\) and has six zeros: 0 and the five weight-four vectors. Every quadratic refinement is \(q+B(w,\cdot)\); the ones with six zeros are exactly those six \(w\), since translating by \(w\) converts the zero equation to \(q(x)=q(w)\). Thus \(S_5\) fixes one of the six odd refinements and permutes the other five. Do not confuse this with the transitive six Sylow packets. This representation has the same \(S_5\) symplectic framework as the [quintic Dwork work of Tsuzuki and Yamauchi](https://arxiv.org/abs/2008.09852); the arithmetic fields and motives are not being identified. Here it is actually realized by the 2-torsion of \(\operatorname{Jac}(Y^2=f_i(X))\): the six branch points are the five roots and infinity, and even subsets modulo complementation have the unique representative avoiding infinity. The 15 nonzero vectors split into five weight-four vectors and ten duads of roots. On distinct duads, \(B=0\) precisely means disjointness, so the Petersen graph is the induced disjointness geometry of these ten vectors. The golden translation groups them into its two cyclic difference classes, the two pentagons of Petersen.

## 4. Bilokon's imbalance, the sharp bit normalization, and a proof of the overlap

For \(p>q>0\), the attached transform of \(\delta=(p-q)/(p+q)\) is exactly \(\mu(\delta)=q/p\). The row with denominator \(p\) has \(\varphi(p)\) new ratios and \(p-1-\varphi(p)\) repeats, because first occurrence is at the reduced denominator. This proves the collision sieve for every \(p\ge2\), also correcting a literal “no new point” reading for composites: even a composite row contains new fractions. Equality of imbalances means equality of primitive unordered directions, not in general integer scaling between two unreduced pairs.

The attachment's empirical conjecture about the overlap of the prime imbalance set \(I\) with \(\mu(I)\) has an elementary exact proof. A coincidence \(\mu(\delta(p,q))=\delta(r,s)\) for primes \(p>q,r>s\) forces \(r:s=(p+q):(p-q)\), in primitive terms. If \(p,q\) are both odd, the primitive pair is \(((p+q)/2,(p-q)/2)\). Exactly one entry is even, which must be 2; the sum case is impossible because \(p+q>4\), so \(p-q=4\). The three primes \(q,q+2,q+4\) then force \(q=3\) by reducing mod 3. If \(q=2\), the primitive pair is \((p+2,p-2)\); the three primes again force \(p=5\). Thus the only two ordered pairs are \((7,3)\) and \((5,2)\), exchanging \(2/5\) and \(3/7\). This is an exact occurrence of the four tracked primes \(\{2,3,5,7\}\), not a link to GRH or a prime gap estimate.

There is a separate useful analytic bridge. For any \(\alpha>0\), the ratio kernel
\[
(\mu(\delta(x,y)))^\alpha=e^{-\alpha|\log x-\log y|}
\]
on positive sizes is PSD. Put \(u=\log x\); the vectors \(\sqrt{2\alpha}\,e^{-\alpha(u-t)}[t\le u]\) in \(L^2(dt)\) have exactly these inner products. On powers of two, \(\alpha=1\) gives the factor \(2^{-|i-j|}\) that was the sharp damping for the [two-flank A002061 defect](../collatz_a002061_covariance_20261204/README.md). On arbitrary increasing sizes it is the product of the consecutive ratios, so it can be updated by one shared vector component and one orthogonal increment per step. This makes the imbalance normalization a real covariance construction; it cannot supply the undamped covariance bound for GRH.

## Exact replay

```js
"use strict";
const assert=require("node:assert/strict");
const mod=(x,p)=>(x%p+p)%p;
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;});
function degrees(G,p){
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
 function rem(a,b){a=a.slice();let v=1;while(mod(v*b.at(-1),p)!==1)v++;
  while(a.length>=b.length){let d=a.length-b.length,c=mod(a.at(-1)*v,p);for(let j=0;j<b.length;j++)a[j+d]=mod(a[j+d]-c*b[j],p);trim(a);}return a;}
 function gcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return a;}
 const F=G.map(x=>mod(x,p));
 function mul(a,b){let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=mod(c[i+j]+a[i]*b[j],p);return rem(trim(c),F);}
 function power(a,n){let b=[1];while(n){if(n%2)b=mul(a,b);a=mul(a,a);n=Math.floor(n/2);}return b;}
 assert.equal(gcd(F,trim(F.slice(1).map((a,i)=>mod(a*(i+1),p)))).length,1);
 let x=[0,1],ds=[];
 for(let i=1;i<=5;i++){x=power(x,p);let y=x.slice();while(y.length<2)y.push(0);y[1]=mod(y[1]-1,p);ds.push(gcd(F,trim(y)).length-1);}
 return ds;
}
const g=[-3,6,0,-5,0,1];
for(const p of [2,223])assert.deepEqual(degrees(g,p),[0,0,0,0,5]);
for(const p of [43,127])assert.deepEqual(degrees(g,p),[3,5,3,5,3]);
assert.deepEqual(degrees(g,5),[1,5,1,5,1]);
const M=65295990306901027307432605914582663658471n,B=4363979042156077274372671744469547889296n;
assert.ok(B>0n&&B<M**4n);
for(const p of primes(97).filter(p=>p!==5)){const a=BigInt(p);assert.equal(M%a,1n);assert.equal(B%a,0n);}
for(const p of [5n,127n,223n]){assert.equal(M%p,1n);assert.equal(B%p,1n);}
function perms(A){return A.length?A.flatMap((a,i)=>perms(A.filter((_,j)=>i!==j)).map(xs=>[a,...xs])):[[]];}
function type(g){let seen=new Set(),ds=[];for(let i=0;i<g.length;i++)if(!seen.has(i)){let j=i,k=0;do{seen.add(j);j=g[j];k++;}while(i!==j);ds.push(k);}
return ds.sort((a,b)=>a-b).join("");}
const S=perms([0,1,2,3,4]),F=[1,2,3,4].flatMap(a=>[0,1,2,3,4].map(b=>[0,1,2,3,4].map(x=>mod(a*x+b,5))));
const trace=g=>g.filter((x,i)=>x===i).length-1;let full=0,first=0,variance=0;
for(const s of S)for(const f of F){full+=type(s)===type(f);first+=trace(s)===trace(f);variance+=(trace(s)-trace(f))**2;}
assert.deepEqual([full,first,variance],[472,852,4800]);
for(let a=1;a<=4;a++)for(let b=0;b<=4;b++){
 const g=F[(a-1)*5+b],v=trace(g),t=trace(g.map(x=>g[x]));
 const eta=[1,4].includes(a)?1:-1,z=a===1?2:a===4?-2:0;
 assert.equal((v*v-t)/2,v+z); assert.equal((v*v+t)/2,2*v+1+eta);
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const red=(a,b)=>{const c=gcd(a,b);return (a/c)+"/"+(b/c)};
const P=primes(400),I=new Set(),J=new Set;
for(const p of P)for(const q of P)if(p>q){I.add(red(p-q,p+q));J.add(red(q,p));}
assert.deepEqual([...I].filter(x=>J.has(x)).sort(),["2/5","3/7"]);
console.log("Verified Frobenius witnesses, the prime packet, character restrictions, agreement densities, and the imbalance overlap.");

```
