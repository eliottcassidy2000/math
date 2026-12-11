# A universal sharp growth base for toric Habiro model defects

Let R be the local or complete cyclic monomial quotient surface 1/d(1,q) and M_a its rank-one weight modules, with notation as in [Nemenyi's adjacent-syzygy and tensor-graph calculation](https://github.com/eliottcassidy2000/math/commit/4e29e5060c3c692ba26461cd23106196d7bb82ae). Put e=e(R), the Hilbert–Samuel multiplicity, and `K=e-1`. For nonzero a let r_a be the number of minimal monomial generators of M_a minus one.

**Exact syzygy growth.** In homological degrees i>=1 one has
~~~
rank Omega^i(M_a) = r_a K^(i-1),
beta_i(M_a)       = e r_a K^(i-1).
~~~
The spectral radius of the weight-transition matrix is exactly K, and each row in its successor core has sum K. Thus the core can be normalized to a finite Markov chain, without imposing irreducibility. For fixed a,b the Tor lengths divided by K^(i-1) are the expected degree-zero tensor-kernel lengths in that chain, with initial measure the first syzygy's weight multiset. The normalized length therefore has an asymptotically periodic profile (possibly identically zero), determined by the recurrent classes and their periods. For every nonzero a, some nonzero partner b attains exponential growth base K in the limsup of i-th roots. The formula recovers the two previously computed endpoints: K=1 for XY=Z^d and K=d-1 for 1/d(1,1).

## Proof
Write A_(a,c) for the count of adjacent syzygies of outgoing weight c. A horizontal gap h between adjacent generators gives c=-h mod d. Since 0<h<d, no free weight ever occurs among successors; the weight-zero row is also zero. The modules are maximal Cohen–Macaulay (each admits a monomial basis over k[u^d,v^d]). Cyclic quotient surfaces have minimal multiplicity: e=embedding dimension minus one, as in [Kollar's monomial account, §6.2](https://web.math.princeton.edu/~kollar/book/modbook20170720-hyper.pdf#page=239). In a local Cohen–Macaulay ring of minimal multiplicity a first syzygy of a maximal Cohen–Macaulay module with no free summand is Ulrich, by [Ulrich modules and minimal multiplicity, Proposition 1.6](https://www.math.nagoya-u.ac.jp/~takahashi/umm10.pdf#page=3) (see the linked paper for authorship). Equivalently, the number of its generators equals e times its rank. This can be applied to each summand, since Ulrich modules are closed under direct summands. Alternatively, reduce the minimal presentation by a minimal reduction Q with maximal-ideal square Qm. The reduced syzygy embeds in the maximal ideal of a free module over R/Q, so it is killed by the maximal ideal and has length e times its rank. Every nonzero successor M_c therefore has e generators and exactly K next successors. These statements hold over any field for the monomial model: the graph, monomial generator and Hilbert-function counts are unchanged by the coefficient field; one may prove the minimal-multiplicity identity over an infinite characteristic-zero field first.

Induction using the direct sum syzygy splitting gives the two formulas. Write P=A/K restricted to the successor weights, let t_b(c) be the length of the kernel of the ordinary product M_c tensor M_b -> M_(c+b), and let nu_a be the first row restricted to successors. The equal-row-sum statement gives
~~~
length Tor_i(M_a,M_b) = K^(i-1) nu_a P^(i-1) t_b, i>=1.
~~~
Here nu_a has total mass r_a. Finite stochastic matrices have only roots of unity on the spectral circle, and those eigenvalues are semisimple by boundedness of powers; the remaining eigenvalues have modulus less than one. This proves the normalized period statement and the spectral radius claim. For sharpness choose any recurrent state c reachable from the first row of a, and choose b=c. For two distinct minimal monomial generators x,y of M_c, x tensor y minus y tensor x is nonzero already after reducing by the maximal ideal, and maps to zero under multiplication, also in characteristic two. Hence t_c(c)>0. The probability that the chain occupies c along one infinite residue class of times has positive limsup, proving that partner c attains K.

A finite replay checked the exact successor row invariant on all 1,101 coprime quotient types with 2<=d<=60 (including quotient types whose core is reducible; e.g. 1/7(1,3)). This is a statement about the toric models, not the genuine Habiro Artin comparison.

~~~js
const gcd=(x,y)=>y?gcd(y,x%y):x;
let count=0;
for(let d=2;d<=60;d++)for(let q=1;q<d;q++){
 if(gcd(d,q)>1)continue;
 let u=1;while(u*q%d!==1)u++;
 const mod=x=>(x%d+d)%d;
 const gens=a=>{
   let hi=d+1,o=[];
   for(let x=0;x<=d;x++){
     const y=a===0&&x===0?d:mod(u*(a-x));
     if(y<hi){o.push(x);hi=y;}
   }
   return o;
 };
 const e=gens(0).length-1;
 for(let a=1;a<d;a++){
   const v=gens(a);
   for(let i=1;i<v.length;i++)if(gens(d-(v[i]-v[i-1])).length!==e)
     throw Error([d,q,a,e]);
 }
 count++;
}
if(count!==1101)throw Error(count);
~~~
