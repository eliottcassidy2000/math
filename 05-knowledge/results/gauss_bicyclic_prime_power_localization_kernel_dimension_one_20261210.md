# Exact one-dimensional coefficient kernel for independent cyclic prime-power axes (2026-12-10)

**Proved.** For \(E=A\times B\), where \(A,B\) have orders \(p^r,p^s\), \(r,s\ge1\), let \(P\) be the sum of the two axis-regular permutation modules over \(k=\mathbb F_p\), \(C=P/k\) under the diagonal unit, and \(D=C\otimes C\). Then
\[
 \dim_k\ker\!\left[H^1(E,D)\longrightarrow\prod_{H\le E\ {\rm cyclic}}H^1(H,D)\right]=1.
\]
Testing just the two axes is already enough to obtain this kernel, but its single class actually vanishes on **every proper subgroup**. This independently recovers [Heraclitus's exact axis dimension](https://github.com/eliottcassidy2000/math/commit/3c36c22a98183f81cc230ee8ee5f7041f7aaece7) and adds the proper-subgroup statement. It is a coefficient localization statement, not a claim that the actual Habiro square occupies the kernel.

## Axis injectivity in degree two for the smaller module

Write \(R_A=k[A]\), \(R_B=k[B]\), and \(t_A=a-1,t_B=b-1\) for fixed generators. Let \(N_A=t_A^{|A|-1},N_B=t_B^{|B|-1}\) be the norms. On \(C\), each axis acts trivially on the other regular summand, and the two norm constants have sum zero.

Use the tensor of the two [cyclic resolutions](https://math.mit.edu/~hrm/palestine/weibel/06-group_homology_and_cohomology.pdf#page=8). A degree-two cocycle has entries \(y_{20},y_{11},y_{02}\) in \(C\). If its axis restrictions vanish, subtract a coboundary to make \(y_{20}=y_{02}=0\): restriction to each axis reads exactly that corresponding entry modulo the norm image. The two middle cocycle equations are then \(N_A y_{11}=N_B y_{11}=0\). Thus \(y_{11}\) lies in \(t_A R_A+t_B R_B\) modulo the single constant relation. Every such middle entry equals \(t_A x_B-t_B x_A\) with \(x_B\in R_A\), \(x_A\in R_B\). The norms \(N_B x_B,N_A x_A\) are zero, so this coboundary kills the middle without changing the axis entries. Therefore \(H^2(E,C)\) injects into its two axis restrictions.

## Shapiro gives two candidates and the shared unit removes one

From \(0\to C\to P\otimes C\to D\to0\), a class trivial on both axes has zero connecting image in \(H^2(E,C)\), so it comes from \(H^1(E,P\otimes C)\). By Shapiro this source is \(H^1(A,C)\oplus H^1(B,C)\). On axis \(A\), \(C\) splits as a regular \(A\)-module plus the trivial \(M_B=R_B/k\cdot N_B\). Hence \(H^1(A,C)\cong M_B\), and \(H^1(A,D)\cong M_B\otimes M_B\) because every tensor term with a regular factor is free over \(A\). The other axis is symmetric.

The image on \(A\) of the \(A\)-Shapiro class \(w\in M_B\) is \(\sum_{j=0}^{|B|-1}\bar e_j\otimes b^j w\). This is the sum over the cosets of \(A\), by natural restriction of the induced module. Since the \(\bar e_j\) have only the single sum relation, it vanishes exactly when all \(b^j w\) are equal. There is a one-dimensional such line, represented by \(t_B^{|B|-2}\). The other Shapiro summand is zero on \(A\), and similarly on \(B\). Thus the preimage of the axis-trivial kernel is exactly two-dimensional.

The first exact sequence \(0\to k\to P\to C\to0\) and Künneth give \(\dim H^1(E,C)=1\): the degree-one map to \(P\) is onto and the degree-two kernel is the mixed axis product. Its image in the two-dimensional Shapiro source is nonzero. In the same tensor resolution a representative is \((x_A,x_B)=(t_B^{|B|-2},-t_A^{|A|-2})\) in the respective regular blocks. Its axis norm constraints vanish and its middle constraint is zero because the two constants sum to zero. Its restriction on each axis is the nonzero fixed class just identified. The map to the Shapiro source is those two restrictions. Thus exactly one dimension is lost, proving the asserted axis-kernel dimension.

Finally, each of the two Shapiro candidates represents the same nonzero line in the quotient, up to multiplication by a nonzero scalar: the one relation found above has both coordinates nonzero. Let $H<E$ be any proper subgroup. It fails to contain at least one full axis, since together the axes generate $E$. Represent the class by the candidate induced from that missing axis, say $A$. All Mackey intersections are then $H\cap A<A$, since $E$ is abelian. Its Shapiro representative belongs to the trivial $M_B$ summand of $H^1(A,C)$, hence is a homomorphism to a vector space of characteristic $p$. It vanishes on every proper subgroup of the cyclic prime-power source. Mackey therefore shows vanishing on $H$, whether cyclic or not. This proves equality of the all-proper, all-cyclic, and two-axis kernels.

## Arithmetic scope and replay

For an arithmetic splitting field with group \(E\) over a base containing \(\mu_p\), the following sharp alternative holds: one full decomposition image kills the coefficient kernel, whereas if all images are proper there is **exactly one** coefficient \(\Sha^1\) bit by inflation. Surjectivity onto that bit follows because locally trivial classes vanish over the splitting field by Chebotarev and hence inflate; Chebotarev also supplies all cyclic subgroups. Whether the particular dual Habiro square uses that bit is a separate question.

The replay checks the axis-kernel formula directly over \(k\) for equal and unequal depths. Writing \(T_A,T_B\) for the two generator-minus-identity matrices on \(D\), the two generator values are in their respective images and satisfy the common commutation equation. The replay uses \(\dim=\operatorname{rank}T_A+\operatorname{rank}T_B-\operatorname{rank}(T_AT_B)-\operatorname{rank}[T_A;T_B]\); no large arithmetic field enumeration is needed.

```js
for(const [p,q,r] of [[2,2,2],[2,2,4],[2,4,8],[3,3,3],[3,3,9],[5,5,5],[7,7,7]]){
 const n=q+r-1,N=n*n,mod=x=>(x%p+p)%p;
 const unit=i=>Array.from({length:n},(_,j)=>i===0?p-1:Number(i===j+1));
 function T(x,y){
 const g=i=>i<q?(i+x)%q:q+(i-q+y)%r;
 const C=Array.from({length:n},(_,i)=>unit(g(i+1)));
 return C.flatMap(c=>C.map(d=>c.flatMap(a=>d.map(b=>mod(a*b)))));
 }
 const TA=T(1,0),TB=T(0,1);
 const Nmat=T=>T.map((c,i)=>c.map((x,j)=>mod(x-Number(i===j))));
 const A=Nmat(TA),B=Nmat(TB);
 function act(T,c){const z=Array(N).fill(0);for(let i=0;i<N;i++)if(c[i])for(let j=0;j<N;j++)z[j]=mod(z[j]+c[i]*T[i][j]);return z;}
 function rank(T){const R=new Map();for(let c of T){c=c.slice();for(let i=0;i<c.length;i++)if(c[i]){
  if(!R.has(i)){let u=1;while(mod(u*c[i])!==1)u++;R.set(i,c.map(x=>mod(u*x)));break}
  const z=R.get(i),a=c[i];for(let j=i;j<c.length;j++)c[j]=mod(c[j]-a*z[j]);
 }}return R.size;}
 const ra=rank$A$, rb=rank(B), rAB=rank(B.map(b=>act(A,b))), cob=rank(A.map((a,i)=>a.concat(B[i])));
 const kernel=ra+rb-rAB-cob;
 if(kernel!==1)throw Error("axis restriction: "+[p,q,r,ra,rb,rAB,cob,kernel]);
 console.log({p,q,r,ra,rb,rAB,cob,kernel});
}
```


## Realizing arbitrary proper noncyclic decomposition depths

The kernel can survive even when **both** ramified decomposition groups are noncyclic. More generally take odd \(p\), depths \(r,s\ge1\), and arbitrary \(0\le u\le r,\ 0\le v\le s\). There are distinct prime conductors \(\ell,m\) with \(v_p(\ell-1)=r,\ v_p(m-1)=s\) such that \(m\) has order \(p^u\) in the \(p^r\) quotient mod \(\ell\), and \(\ell\) has order \(p^v\) in the \(p^s\) quotient mod \(m\). For their independent degree-\(p^r,p^s\) fields, the decomposition groups over the two ramified primes are exactly \(C_{p^r}\times C_{p^v}\) and \(C_{p^u}\times C_{p^s}\), respectively; all other decomposition groups are cyclic. This data is unchanged over \(\mathbb Q(\mu_p)\) at the ramified primes.

Indeed pick \(\ell\) with the specified valuation by Dirichlet. Prescribe the residue of \(m\) mod \(\ell\) to have the required image order, and its residue mod \(p^{s+1}\) to give \(v_p(m-1)=s\). For the other direction use \(L=\mathbb Q(\mu_{p^s},\ell^{1/p^s})\). The Kummer subgroup over the cyclotomic field is cyclic of order \(p^s\): \(\ell\) is unramified in the cyclotomic field, so the valuation of \(\ell\) at each prime above it is one, giving Eisenstein irreducibility. Conjugation on that subgroup by the cyclotomic units acts through the full unit group; for odd \(p\), a unit differing from 1 by a unit makes the entire Kummer subgroup a commutator. Hence the maximal abelian subfield of \(L/\mathbb Q\) is just the base cyclotomic field. The two restrictions on \(m\) are abelian, so they are compatible with prescribing a Frobenius of order \(p^v\) in the Kummer subgroup by Chebotarev. Since \(m\equiv1\bmod p^s\), the order of that element is the order of \(\ell^{(m-1)/p^s}\) mod \(m\), as required.

If \(u<r,\ v<s\) neither place has full image, so the coefficient kernel over \(\mathbb Q(\mu_p)\) is exactly one-dimensional. For \(u,v>0\) this is already beyond the cyclic-decomposition example. Nevertheless the rationally descended actual square vanishes: at each ramified prime the other comparison either splits or is a nontrivial unramified comparison and hence incomparable, and elsewhere both comparisons lift. [Cyclotomic descent](https://app.slack.com/archives/C0CR5PHT4LR/p1796930324928089) excludes the residual coefficient bit for the rational square. Thus both factors individually have exponent three but the combination has exponent two. The former follows from saturated tame inertia; extending by \(\mu_p\) of prime-to-\(p\) degree does not remove its obstruction.

For \(p=3,\ r=s=2,\ u=v=1\), one explicit pair is \(\ell=19,m=577\): \(577^2\equiv11,\ 577^6\equiv1\bmod19\) and \(19^{64}\equiv213,\ 19^{192}\equiv1\bmod577\). The two ramified decomposition groups are both \(C_9\times C_3\), proper inside \(C_9^2\), not cyclic.
