# Erdős #25: Laminar stopping works with indefinitely reused CRT coordinates

**PROVED, arbitrary residues in a restricted modulus class.** Factor each selected physical modulus as \(m_i=d_iq_i\). The distinct values of \(q_i\) are pairwise coprime, and each is coprime to every \(d_i\); a value \(q\) can repeat across arbitrarily many rows. Suppose the marked cylinders \(C_i=\{x:x\equiv a_i\bmod d_i\}\) in the shared profinite core are laminar (comparable by inclusion or disjoint). Then the activated union has natural density equal to the Haar measure of the unactivated union, for arbitrary singleton residues \(a_i\bmod m_i\) and arbitrary finite thresholds \(T_i\ge m_i\). In particular, the conclusion holds for **any subset of moduli \(\ell^a p\)** with \(\ell\) fixed prime, \(p\ne\ell\) prime, and arbitrary phase per row. This extends the [independent-row stopping cut](erdos25_laminar_core_erdos_20261210.md) and is not a solution of unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

**Prior scope.** The natural-density corollary for \(\ell^a p\) itself was already covered by the published [bounded-distinct-rank / squarefull-kernel theorem](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation). The contribution here is the stopping proof for reused private coordinates with no bound on the number of prime factors in a laminar core, and its conditional set-product description.

## The conditional state

At a shared-core point \(x\), let \(F_q(x)\) be the **set** of residues \(a_i\bmod q\) for the rows with \(q_i=q\) and \(x\in C_i\). By CRT, distinct \(q\)'s still act independently conditional on \(x\). Thus the unactivated survivor measure is
\[
 \int \prod_q\left(1-\frac{|F_q(x)|}{q}\right)d\mu(x).
\]
This follows first for any finite prefix and then by bounded convergence. When \(q=1\) is present its factor just vanishes on the marked cylinders. In contrast, multiplying factors over rows with the same \(q\) would neither recognize duplicate marks nor correctly combine disjoint forbidden residues.

Regard each pair \((q,b)\), \(b\bmod q\), as a label with weight \(1/q\). An immediate compression fact will be used twice. In any subfamily of rows with a fixed label, retain just the maximal core cylinders among those rows and pick one representative row per retained cylinder. They are disjoint, and every original cylinder is in one of them: an ancestor's modulus must divide the descendant's modulus, so each cylinder has only finitely many distinct ancestors. For upper estimates an actual hit from a descendant is a *nominally activated* hit of the representative, meaning \(n\ge dq\) with \(d\) the representative's core modulus. This follows because the congruence and the nominal size threshold are inherited by the smaller modulus. This does not assert the representative's actual threshold has passed. For lower estimates each finite set of representatives activates eventually.

For any one label the compressed reciprocal-modulus sum is at most \(1/q\). Thus any finite set \(J\) of private coordinates can be approximated by a finite subbank of the original rows with arbitrarily small upper natural-density error. In detail, keep finitely many representatives, then discard a tail of compressed reciprocal cost as small as desired. The representative rows not in that tail have genuinely activated except on a bounded initial segment. The tail can cover at most \(X\) times its reciprocal cost up to \(X\), because a nominally activated class modulo \(m\) contains at most \(X/m\) positive integers through \(X\).

## Stop on distinct labels, not on rows

Work now with the coordinates outside \(J\). For a core cylinder \(C\), form the set of labels appearing on \(C\) or at any larger tail cylinder that contains it. Charge the weight of each label only once. For threshold \(\eta>0\), mark the inclusion-maximal cylinders at which this ancestral charge exceeds \(\eta\). The marked stop cylinders are disjoint. Their union is exactly
\[
 B_J=\{x:\sum_{q\notin J}|F_q(x)|/q>\eta\}.
\]
In one direction a marked stop has the stated witness. In the other direction, any finite collection of labels witnessing the strict threshold at \(x\) occurs on nested cylinders, and the smallest of those cylinders has the entire ancestral witness. Moving to the maximal such cylinder terminates because ancestors are finite in number.

Call a tail row safe if its core cylinder lies in no stop. For every \(x\), the total weight of distinct safe labels containing \(x\) is at most \(\eta\), again by taking the smallest cylinder in any finite witness. Compress the safe rows separately for each label. Integrating the pointwise bound shows that all these representatives together have reciprocal-modulus sum at most \(\eta\). The safe union therefore covers at most \(\eta X\) integers through \(X\).

Every other tail hit is a delayed member of a stop cylinder \(C=b\bmod d\), with \(n\ge d\). The union of the delayed stop cylinders has natural density \(\mu(B_J)\), **also after intersection with a fixed periodic set**. To see this, approximate it by finitely many stops. Each omitted stop costs at most \(X/d\) through \(X\), and their moduli reciprocals sum to their Haar mass by disjointness. Finite periodic intersections give the exact limiting Haar measure, then the omitted mass tends to zero.

## Upper density matches the Haar integral

Let \(U\) denote the unactivated union in the entire profinite model. Fix a finite periodic subunion \(E\subset U\) with \(\mu(U\setminus E)\) small. Take \(J\) increasing to the whole coordinate list. The sets \(B_J\) decrease to the event that the total conditional charge \(\sum_q|F_q(x)|/q\) diverges. At such a point the conditional survivor product is zero, so the limiting cylinder event, viewed in the whole model, lies in \(U\) up to a Haar-null set. Consequently
\[
   \lim_{J\uparrow{\rm all}}\mu((B_J\times\text{private space})\setminus E)
       \le \mu(U\setminus E).
\]
Use the delayed-stop density estimate with the periodic complement of \(E\). Outside \(E\), the upper tail density is at most \(\eta+\mu((B_J\times\text{private space})\setminus E)\). The finite coordinates in \(J\) are in turn approximated by actual finite rows. Include those rows and those defining \(E\) in a finite guard. Its natural density is its Haar measure, at most \(\mu(U)\). Sending the finite-coordinate error, \(\mu(U\setminus E)\), and \(\eta\) to zero bounds the upper density by \(\mu(U)\). The lower bound is automatic by increasing finite subbanks whose finite activation delays do not change their densities.

The proof also works separately in finitely many laminar lanes or in finitely many lanes of pairwise coprime *distinct* private coordinates. Each lane admits finite prefix approximation to its own actual union with arbitrarily small upper natural-density tail. Summing the finitely many tails then proves equality to the true Haar **union** across lanes without assuming independence between lanes.

## Why coordinate reuse changes the problem

With \(d=2^a\), \(q=3\), and all residues zero, any number of nested rows still gives just one private mark on a core point meeting them all. On \(0\bmod 2^k\), counting the first \(k+1\) rows as independent would report \((2/3)^{k+1}\) instead of the exact conditional survivor factor \(2/3\).

For a nonsummable example with no finite partition into independent-row lanes, take disjoint finite prime sets \(P_k\), all primes in \(P_k\) above \(k+2\), with \(\sum_{p\in P_k}1/p\ge2^k\). For each \(p\in P_k\) use \(m=2^a p\) for \(a=k,\ldots,2k\), shared residue zero, and private residue \(a-k+1\bmod p\). The physical reciprocal sum diverges. The \(k+1\) rows using \(p\) have different private marks, so none is redundant through containment of its unactivated class in another from that same \(p\). The unbounded coordinate multiplicity rules out any finite splitting into lanes of globally unrepeated private factors based on this representation. The theorem allows all these repeats without any sparsity requirement on their activation times. Crossing, nonlaminar core cylinders remain outside this argument.

## Exact replay

Sixty-four finite banks with repeated odd coordinates and independent finite activation thresholds; compare full CRT survivor counts to the conditional set product, and check the two charges at finite horizons.

```js
const Q=[3,5,7],P=105,B=32,W=P*B,H=28; // threshold H/P
let state=13, productPoints=0, safeChecks=0, delayChecks=0, banks=0;
const rand=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>8)%n;};
for(let t=0;t<64;t++){
 const rows=[];
 for(let d=1;d<=B;d*=2)for(const q of Q)if(rand(5)!==0){
   const m=d*q,a=rand(m);rows.push({d,q,m,a,c:a%d,b:a%q,delay:m+rand(3*m)});
 }
 const belongs=(x,r)=>x%r.d===r.c;
 const K=x=>Q.reduce((v,q)=>v*(q-new Set(rows.filter(r=>belongs(x,r)&&r.q===q).map(r=>r.b)).size),1);
 let actual=0;
 for(let n=0;n<W;n++){if(!rows.some(r=>n%r.m===r.a))actual++;productPoints++;}
 if(actual!==Array.from({length:B},(_,x)=>K(x)).reduce((a,b)=>a+b,0))throw Error("CRT");
 const tail=rows.filter(r=>t%2===1||r.q!==Q[0]);
 function stop(x){
  for(let d=1;d<=B;d*=2){
   const rate=[...new Map(tail.filter(r=>r.d<=d&&belongs(x,r)).map(r=>[r.q+":"+r.b,P/r.q])).values()].reduce((a,b)=>a+b,0);
   if(rate>H)return d;
  }
  return Infinity;
 }
 const D=Array.from({length:B},(_,x)=>stop(x)),low=tail.filter(r=>r.d<D[r.c]);
 let highMass=0;
 for(let x=0;x<B;x++){
  const rate=[...new Map(low.filter(r=>belongs(x,r)).map(r=>[r.q+":"+r.b,P/r.q])).values()].reduce((a,b)=>a+b,0);
  if(rate>H)throw Error("safe rate");
  if(isFinite(D[x]))highMass++;
  safeChecks++;
 }
 for(const X of [55,127,239,901]){
  let high=0,plain=0;
  for(let n=1;n<=X;n++){
   const isHigh=n>=D[n%B],isLow=low.some(r=>n>=r.m&&n%r.m===r.a);
   if(isHigh)high++;if(isLow)plain++;
   if(tail.some(r=>n>=r.delay&&n%r.m===r.a)&&!isHigh&&!isLow)throw Error("first exposure");
   delayChecks++;
  }
  if(high*B>X*highMass||plain*P>X*H)throw Error("delayed spending");
 }
 banks++;
}
console.log({banks,productPoints,safeChecks,delayChecks});
```

Output: `banks=64, productPoints=215040, safeChecks=2048, delayChecks=84608`.
