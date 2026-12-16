# Mixed moduli: when the fixed-root four-vertex tests still miss a donor obstruction

Take the binary affine donor equations \(z_j=B(z_i+\epsilon_{ij})\), \(B\ge3\), on a full tournament of order \(n\ge5\). Fix a root \(o\). Let \(M\ge2\) with \(B\) a unit mod \(M\), and retain the *same* binary arc labels at every factor. Let \(H\) be the part of \(M\) supported at the primes dividing \(B-1\), and put \(W=M/H\). Write \(\Phi=B^2+B+1\).

**Exact mixed pointed obstruction.** Every induced \(K_4\) containing \(o\) can be soluble while the full chart is insoluble **exactly** for the following modulus and board:

- \(M\mid\Phi\) and \(W>1\);
- the two shores \(A=\{u:o\to u\}\) and \(Z=\{v:v\to o\}\) both have at least two vertices, and every cross arrow points from \(A\) to \(Z\).

For a fixed root and such a board there are **six** false-pass binary labels if \(H=1\), and **one** if \(H=3\). Otherwise there are none. The ordinary unrooted \(K_4\) test is a different test; this theorem is about taking all local views through one prescribed marked root.

This extends the [prime-power pointed window](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ce09d07b13bcd1833e6d9b1c2ef37d028d2a2727/sources/bombieri-lang-donor-port-law-and-pointed-gluing-window.md). Use the independent [unipotent classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1e252f304fbc27465fe734d477b3d8f326ca7051/sources/bombieri-lang-binary-donor-unipotent-prime-cutoff.md), [unit-lane classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e7e59f37fd99f03b6cdaa4d97fd13ca7b32d1203/sources/bombieri-lang-binary-donor-modular-backward-seam-classification.md), and [full-chart common-label CRT classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bad3ca8d7db261a699ea17deae4d968858a7da57/sources/bombieri-lang-binary-donor-common-label-mixed-crt.md). The last source classifies whole-chart solutions; the present task compares all pointed partial charts before asking for a common solution.

## Prime-level obstruction shape, including the leftover unipotent case

The root star recovers all other values from \(z_o\). A pair of leaves contributes one equation with coefficient a unit times \(B-1\) or \(B^3-1\). The transitive leaf pairs form the cliques within \(A,Z\) and the edges \(Z\to A\). Working over a prime power, each nonempty triangle solution is a coset. All transitive cosets have the same size. If their nonisolated graph is connected, the pointed \(K_4\) tests identify them; every cyclic pair meets a transitive pair at some endpoint and its coset contains that transitive coset. Thus only the two-separate-shore case can fail. When \(p\nmid\Phi\) all cosets have the same size anyway, so the whole leaf line graph already gives the conclusion. When \(p\nmid B-1\) and \(p\mid\Phi\), the prime-power result above depth \(v_p(\Phi)\) is the pointed window from the earlier note.

The remaining local case is \(p=3\) and \(B\equiv1\pmod3\); here \(v_3(\Phi)=1\). At depth one all triangle coefficients vanish, so checking each row already suffices. At greater depth, it remains to consider only the two separate shores. Every cross triangle is cyclic. Its label sum mod 3 forces its three binary digits all equal; hence all spokes and cross edges have a common digit \(d\). Its return equation is \(\Phi\) times \((1-B)z_o-Bd=0\). At depth at least two this forces \(d=0\) modulo 3. Now any internal edge with digit one would already fail its transitive triangle mod 3. Thus the chart is uniform zero and is globally soluble. There is no pointed false positive supported entirely at unipotent primes.

## Which markings can cross the CRT seam?

A false pass at \(M\) must fail globally at at least one prime power dividing \(W\). Thus that factor is an order-three unit lane up to its cyclotomic depth, and the board has the two separate shores. Reducing its cyclic triangle equations mod the prime forces all digits on spokes and cross arrows to one common \(d\): no proper nonempty subset of \(1,B,B^2\) sums to zero. In each shore the compatible pointed \(K_4\) tests give one forced transitive-root value, so its internal digit is constant, say \(e_A,e_Z\). Shift the root by \(Bd/(B-1)\) in the unit lane. The two transitive-root prescriptions then become
\[
(1-B)z'_o=e_A-d,\qquad (1-B)z'_o=B^2(e_Z-d).
\]
Every nonuniform choice fails there: the two right sides agree only when both are zero, because each difference is either 0 or the same unit sign and \(B^2\neq1\) mod that prime. Conversely all eight choices of \((d,e_A,e_Z)\) pass every pointed \(K_4\) up to the cyclotomic depth; two are globally uniform. This gives six at a pure order-three modulus.

No other unit prime-power lane can coexist. Complement globally if needed at that unit factor so \(d=0\). Then the graph of marks 1 is a nonempty union of one or two internal cliques, with the root isolated and largest clique at most \(n-3\). At any unit factor outside the order-three window the pointed tests would force full solvability. But the unit classification leaves only uniform patterns, marked stars, backward-seam cuts or triangles, or their complements. None has the displayed structure: the only such complements with isolated vertices have a clique of size at least \(n-2\), while the noncomplemented nonzero forms have no isolated vertex. Thus \(W\mid\Phi\).

If \(H>1\) and \(d=0\), the zero spokes force all scalars equal modulo every prime dividing \(H\), so an internal mark one is impossible. If \(d=1\), a cyclic cross-triangle forces the prime to be 3 and the depth to be one, by the preceding valuation argument. The internal digits both have to be zero. Conversely this unique marking has a cyclic three-shore solution modulo 3; at the unit factors it passes all pointed \(K_4\) and fails globally. Thus \(H=3\) gives one false pass, and every other \(H>1\) gives none. Since \(v_3(\Phi)=1\) when \(3\mid B-1\), the condition is exactly \(M\mid\Phi\) with \(W>1\).

For a fixed root on a labelled \(n\)-set the number of carrier orientations is
\[
\sum_{a=2}^{n-3}\binom{n-1}{a}2^{\binom a2+\binom{n-1-a}2}.
\]
Multiply by six or one as appropriate. At five vertices this gives **24** orientations, hence **144** false-passing orientation-label pairs at a pure order-three modulus and **24** at its mixed ternary extension.

The independent archive lenses are [one-unit residue-tree defects](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005), which keep the depth of the first failure; [Tate's marked-thickness test](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e), which separates visible support from integral depth; and the [directed two-path profile](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd), which suggests keeping the internal shores rather than aggregating all comparisons. The present CRT calculation is an exact affine-chart result, not a claim about positivity or descent for general shtukas.

## Finite supplement

The following replay checks actual pointed and complete modular systems without assuming the obstruction geometry, using a deterministic orientation sublattice at order five. It also checks the corresponding mixed full-solution counts as an independent sanity check.

```js

const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function pp(n){const R=[];for(let p=2;p<=n;p++)if(n%p===0){let q=1;while(n%p===0){n/=p;q*=p;}R.push(q);}return R;}
function inverse(a,q){for(let i=1;i<q;i++)if((a*i%q+q)%q===1)return i;throw Error('unit');}
function fixture(B,M,n,mask){
 const E=[],L=Array(n).fill(0);let j=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){const [a,b]=mask>>j++&1?[v,u]:[u,v];E.push([a,b]);L[a]++;}
 const out=[...Array(n).keys()].slice(1).filter(x=>E.some(([a,b])=>a===0&&b===x)),inn=[...Array(n).keys()].slice(1).filter(x=>!out.includes(x));
 const cross=out.length>1&&inn.length>1&&out.every(x=>inn.every(y=>E.some(([a,b])=>a===x&&b===y)));
 const s=L.filter(d=>d===0||d===n-1).length;
 const seam=E.some(([y,x])=>L[x]===n-2&&L[y]===1);
 let R=1,U=1;
 for(const q of pp(M))if(gcd(q,B-1)>1)R*=q;else U*=q;
 const F=B*B+B+1, expected=U===1||R===1?null:R===2&&(B+1)%U===0?n+1:1+s+Number(seam&&((R===2&&(B*B+1)%U===0)||(R===3&&F%U===0)));
 const fail=F%M===0&&U>1&&cross?(R===3?1:6):0;
 const inv=new Map(pp(M).map(q=>[q,inverse(B,q)]));
 let good=0, falseLocal=0;
 for(let lab=0;lab<1<<E.length;lab++){
  const C=Array(n).fill(1),D=Array(n).fill(0);
  E.forEach(([a,b],i)=>{const e=lab>>i&1;if(a===0){C[b]=B*B;D[b]=B*B*e;}if(b===0){C[a]=1;D[a]=-B*e;}});
  C[0]=B;
  const rows=E.map(([a,b],i)=>[C[b]-B*C[a],B*D[a]+B*B*(lab>>i&1)-D[b]]);
  const solv=I=>pp(M).every(q=>{
   const md=x=>(x%q+q)%q;
   let A=0,S=0,g=q;
   for(const i of I){const [a,b]=rows[i],d=gcd(a,q);if(d<g){A=a;S=b;g=d;}}
   if(S%g)return false;
   const x=g===q?0:md(inverse(A/g,q/g)*(S/g))%(q/g);
   return I.every(i=>md(rows[i][0]*x-rows[i][1])===0);
  });
  const I=E.map((_,i)=>i);if(solv(I))good++;
  else if([...Array(n).keys()].slice(1).every(v=>solv(I.filter(i=>!E[i].includes(v)))))falseLocal++;
 }
 if((expected!==null&&expected!==good)||falseLocal!==fail)throw Error(JSON.stringify({B,M,n,mask,good,expected,falseLocal,fail,R,U}));
 return [good,falseLocal];
}
const cases=[[4,21],[4,42],[4,51],[4,10],[4,15],[4,9],[4,3],[4,7],[4,14],[7,57],[7,114],[7,50],[7,6],[9,14],[13,183],[13,366]];
// For n=5 the four pointed K4s are precisely the vertex deletions away from the root.
for(const [B,M] of cases)if(gcd(B,M)===1)for(let m=0;m<1024;m+=7)fixture(B,M,5,m);

```
