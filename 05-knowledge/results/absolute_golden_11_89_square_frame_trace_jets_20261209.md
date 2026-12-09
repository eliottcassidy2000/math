# An absolute comparison test from 11, 89, and two kinds of square packing

**PROVED:** the one-line versus full-lattice clock obstruction at 11 and 89; a marked determinant-one lift with an exact trace class, Smith depth, and logarithmic height; the sharp first golden-commutator jet test; an integral rank-four packing/golden coefficient algebra; and a square-chart threshold in the 89-point Gaussian quotient. **OPEN:** an absolute shtuka on the arithmetic base, and any Stepanov height gain in that category.

Main inherited inputs: [signed decimal 89/11 reframe](signed_89_11_curvature_moore_layers_20261208.md), [the selected 11 packing ideal](golden_eleven_third_gap_wheel_20261203/README.md), [the 11-square octic](square11_octic_langlands_collatz_20261006.md), [Gaussian square torus](fermat_square_torus_odd_girth_spectral_factor_and_leg_cutoff_20261209.md), [Tate lattice boundary](elliptic_integral_comparison_tate_isogeny_20261209.md), [ray-mark height](absolute_shtuka_ray_mark_height_20261209/README.md), [rank-one Kummer overlap](absolute_shtuka_kummer_torsor_overlap_20261209.md), [low-dimensional mixed trace criterion](three_way_rotation_mixed_trace_collatz_receipts_chanpak_intervals_20261209.md), and [Pisano gaps and degrees](prime_gap_horizon_golden_pisano_p2qr_20261209.md). These are comparison tests in a fixed ordinary lattice, motivated by [Scholze's Frobenius flow](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), not identifications of integer absolute shtukas.

Besides named searches, a deterministic breadth sampler chose one hit from each nonempty older result list for Schur, Newton, unimodular, ramification, and transport. It recovered the [October incidence observer](e_atlas_20261019.md), [joint-boundary completion](planar_joint_boundary_newton_cone_20261019.md), [weak root migration](chanpak_bank_fusion_20261117/migration/WEAK.md), [horizontal cubic cover](cubic_denominator53_20261130/HORIZONTAL-SEARCH.md), and [run-shuffle allocation](weighted_core_transport_20261020/allocation.md). The useful tests were not shared numbers: keep the root lost by an incidence observer, enforce both boundary reductions, measure content before iterating, and separate full-label splitting from the trace of a multivalued comparison. The last one prompted the explicit distinction here between an exactly prescribed trace, its first jet, and an actual integral frame.

## 1. The 11 contact quotient creates a spurious quarter-return if read as a whole lattice

Put \(M=\begin{pmatrix}1&1\\1&0\end{pmatrix}\), with golden eigenvalues \(\phi,\bar\phi\). In the corresponding eigenline convention of the inherited eleven-square contact chart, \(4I-M\) has determinant 11, and
\[
       M^5-I=(4I-M)(I+2M),\qquad \det(I+2M)=-1 .
\]
The packing lattice quotient thus follows **one** golden eigenbranch, the root \(4\bmod11\), whose order is 5; the conjugate root has order 10. At 89 the full matrix instead has
\[
       M^{11}=55I+89M,\qquad 55^2=-1\bmod89 .
\]
For the specific marks “selected branch at 11 returns to \(+1\), full 89 lattice returns to \(55I\),” a common tick exists: **55** is the first. At that tick the other 11 branch is \(-1\). If one mistakenly promotes the selected contact mark to **identity on the whole 11 lattice**, *no* tick works. That failure is not about a slow search: identity at 11 requires an even tick, and the scalar \(55I\) at 89 has determinant \(-1\) and requires an odd tick. Indeed no matrix in \({\rm GL}_2(\mathbb Z)\) realizes both full marks: its determinant would have to be \(+1\) at 11 and \(-1\) at 89, with only one global sign available.

The obstruction persists at all depths. The selected 11 eigenvalue has order \(5\cdot11^{a-1}\bmod 11^a\), from the displayed factorization and Hensel's lemma. The full order is \(10\cdot11^{a-1}\), also directly from \(M^{10}-I=11M^5\). At \(89^b\) the first scalar time is \(u_b=11\cdot89^{b-1}\) and its scalar \(s_b\) is the Hensel root of \(-1\) reducing to 55; the order is \(4u_b\). For the scalar-time assertion use the Fibonacci matrix power formula: on a multiple \(11k\) the off-diagonal coefficient from \((55I+89M)^k\) has valuation exactly \(1+v_{89}(k)\). The linear term is uniquely least; for higher binomial terms use \(v_p\binom{k}{j}\ge v_p(k)-v_p(j)\) and \(j-v_p(j)\ge2\) for odd \(p,j\ge2\). The odd time \(u_b\) forces the square of its scalar to be \(-1\). Thus the selected branch and the quarter-mark still have compatible times, the least absolute one being \(5\cdot11^{\max(1,a-1)}89^{b-1}\): use an odd signed multiple of that number with the desired residue modulo \(4u_b\). The full-lattice version stays impossible.

**A separate decimal hostile.** Ask instead for \(+I\) on the whole 11 lattice, \(-I\) on the whole 89 lattice, and \(+I\) in the decimal frame modulo 100. These requirements have determinant \(+1\) everywhere. The first forces a multiple of 10, the second a time \(22\bmod44\), and the decimal mark a multiple of 300. The last two conflict mod 4. This persists if the decimal depth increases, since already modulo 10 the full Fibonacci period 60 is divisible by 4. The signed reframing \(89=-11\bmod100\) is real, but does not justify treating the three local return clocks as independently selectable.

## 2. Relax the clock, not the determinant: an exact integral trace lift

This section reuses the square-packing distinction between keeping an enclosing norm and forcing one prescribed set of directions. Let \(A,B>2\) be coprime. Prescribe \(X\equiv I\bmod A,\ X\equiv-I\bmod B\) for one \(X\in{\rm SL}_2(\mathbb Z)\), with an ordinary fixed basis. All possible traces are **exactly**
\[
         T\equiv2\bmod A^2,\qquad T\equiv-2\bmod B^2 .
\]
Indeed at a sign \(s=\pm1\) and modulus \(m\), \(\det(X-sI)=2-sT\) is divisible by \(m^2\), not merely by \(m\). Conversely write \(N=AB\), choose a centered \(r\) equal to \(1\bmod A,-1\bmod B\) and put \(d=T-r\). Then
\[
                 X=\begin{pmatrix}r&N\\ (rd-1)/N&d\end{pmatrix}
\]
works, since \(rd-1=(r-s)(d-s)+s(T-2s)\) is divisible by \(m^2\) on both marks. The off-diagonal entry \(N\) forces the first local Smith depth of \(X-sI\) to be precisely \(v_p(N)\); its second is \(v_p(T-2s)-v_p(N)\). Thus the doubled trace modulus measures total contact depth and the **marked off-diagonal entry** supplies the individual depth. Allowing any trace in this CRT progression is not the same as permitting an arbitrary change of the local scalar marks.

Let \(T_0\) be the centered CRT representative. The minimum \(|T|\) is \(|T_0|\). The construction realizes it with each entry bounded by \(|T_0|+2N\), and any realizing matrix has max entry at least \(|T_0|/2\). In particular logarithmic matrix height is at most \(2\log N+O(1)\). This is not an artifact of entry height: the real spectral radius is at least \(|T|/2\), independently of the norm or basis. So a marked real unit-square frame cannot become an isometry by changing the basis. The coefficient 2 is sharp as a **uniform** claim for unbalanced depths: neither \(T-2\) nor \(T+2\) is zero, hence \(|T|\ge \max(A^2,B^2)-2\), and one modulus may be held fixed.

For \(A=11,B=89\) the nearest trace is 205944; one realization is
\[
              \begin{pmatrix}177&979\\37202&205767\end{pmatrix}.
\]
With the decimal mark, \(A=1100,B=89\), the nearest trace is 1282600002, realized by
\[
              \begin{pmatrix}-42899&97900\\-562043900&1282642901\end{pmatrix}.
\]
Thus the three local determinant-one scalar marks *do* glue in a common integral lattice if we cease requiring a golden clock. This is not a free commuting lift. The centralizer of \(M\) in integral matrices is \(\mathbb Z[M]\simeq\mathbb Z[\phi]\) (solve the commutator in the displayed basis), and its determinant-one units are \(\pm M^{2j}\). For completeness, a positive unit of \(\mathbb Z[\phi]\) can be multiplied by a power of \(\phi\) until it lies in \([1,\phi)\). Its conjugate is then \(\pm1/u\); the coefficient of \(\phi\), \((u-\bar u)/\sqrt5\), lies in \([0,1)\) and is integral, hence the reduced unit is 1. In the mark \(+I\) at 11, the global sign must be plus, because \(-I\) is not a power of \(M\bmod11\). So **even allowing every determinant-one golden-linear endomorphism does not repair the decimal obstruction**. Without the decimal mark the least absolute commuting tick is \( \operatorname{lcm}(10\cdot11^{a-1},44\cdot89^{b-1})/2\); its archimedean logarithmic height is linear in that tick, not in the log modulus. The determinant-only upper bound, the same-frame unit price, and radius of a residue class are three different comparisons.

### A first higher jet detects the price of preserving the golden frame

Fix \(p\ne2,5\), \(s=\pm1\), scalar depth \(e\), and trace \(T\) with \(v_p(T-2s)=2e\). A determinant-one matrix \(X\) with \(X\equiv sI\bmod p^e\) which commutes with \(M\) to precision \(p^{2e}\) must satisfy
\[
             \frac{T-2s}{s p^{2e}}\equiv 5z^2\pmod p .
\]
In fact write \(X=sI+p^eY\). Then \(Y\bmod p^e\) commutes with \(M\) and is traceless modulo \(p^e\) by the determinant equation. Over this odd ring it must be a multiple of \(2M-I\), whose determinant is \(-5\). The exact scalar determinant identity gives the stated square test (even mod \(p^e\)). Conversely the unit square test suffices **locally**: \((T^2-4)/(5p^{2e})\) is a square unit by Hensel, so choose \(z\) with \(5p^{2e} z^2=T^2-4\) and use \(X=(TI+p^e z(2M-I))/2\). This commutes exactly locally, has the required scalar reduction and determinant one.

For the trace-optimal \(T=205944\), the two residues of the normalized defect are **8 mod 11 and 63 mod 89**, neither in \(5(\mathbb F_p^\times)^2\). Thus no lift at that trace even preserves the golden frame to the next depth at either prime. The first centered trace in that CRT progression passing both first-jet tests is \(-4586261\), with residues 3 and 45; a finite arithmetic scan is given below. Passing the local square tests does not prove a global commuting matrix of that trace. This is a concrete next input for an absolute comparison: treat the trace-defect section, exterior determinant line, and commutator jet as independent parts of the object. None can be replaced by the list of least periods.

## 3. A square-chart test where the golden return really acts as a quarter-turn

For \(a=F_{r+1},b=F_r\), set \(N_r=F_{2r+1}=a^2+b^2\) and \(\lambda=F_{2r}\). The matrix \(M^{2r+1}\) becomes \(\lambda I\bmod N_r\) and has odd determinant sign, hence \(\lambda^2=-1\bmod N_r\). This is exactly a square-grid quarter-turn: \(b\lambda\equiv(-1)^{r+1}a\), by \(b\lambda=b^2(2a-b)\) and Cassini's identity \(a^2-ab-b^2=(-1)^r\). Consequently the matching Gaussian quotient of norm \(N_r\) is obtained by \(i\mapsto\lambda\) on the kernel \((a-(-1)^{r+1}bi)\) (the index is the same on both sides). For \(r=5\) it is \((8-5i)\), with \(N_r=89,\lambda=55\). This is the exact square-lattice clock read by the golden scalar, not a hypothesis about equal-sized square packings.

There is a simple new **packing/injectivity threshold** in these Gaussian quotients. For primitive positive \(a>b\), an axis-parallel square array of lattice sites with \(a\) sites on a side injects in \(\mathbb Z[i]/(a\pm bi)\), and the next side length \(a+1\) has exactly \(2(a+1-b)\) colliding pairs and no triple collision. The shortest nonzero periods in max norm are the unit rotations of \((a,b)\); all nonunit multiples have Euclidean norm at least \(\sqrt{2(a^2+b^2)}>\sqrt2\,a\), too large for the difference box \([-a,a]^2\). Each of the two unoriented unit directions gives \((a+1-a)(a+1-b)\) pairs. Two different period steps forming a triple would have a sum or difference with a coordinate of size \(2a\) or \(a+b\), impossible. Thus at 89 the \(8\times8\) chart is injective, and the \(9\times9\) chart gives **73** distinct residues. This is a phase-grid packing test, not the independent equal-unit-square optimization problem. The elementary Fibonacci rectangle \(144\times89\) also admits the Euclidean dissection into the eleven squares of sides \(F_{11},\ldots,F_1\); again these are unequal squares of a rectangular chart, not Trump's packing.

A mixed integral coefficient object preserves **both** readings: set \(R=\begin{pmatrix}0&-1\\1&0\end{pmatrix}\) and \(C=M\otimes R\) on one rank-four lattice. Then
\[
  M\otimes I=-C^2-I,\qquad I\otimes R=-C^3-2C,\qquad
  \mathbb Z[C]=\mathbb Z[\phi,i].
\]
Thus a **single** mixed operator recovers the two labeled channels by integral polynomials, not just rational eigenprojectors. Its polynomial is \(X^4+3X^2+1\), discriminant 400. Away from 2 and 5 it gives an étale coefficient algebra, at 11 two unramified quadratic factors, at 89 four split factors. At 11 the Gaussian reading must move to a two-dimensional unramified factor whereas both real-golden branches are already rational locally; at 89 they all split. The polynomial's Frobenius **on eigenbranches** is an ordinary finite-étale Frobenius; the **operator clock** is separate. Its clock order modulo \(11^a\) is \(20\cdot11^{a-1}\), *twice* that of \(M\), because the first golden scalar time has \(R^t=-I\). At \(89^b\) it is \(22\cdot89^{b-1}\), *half*, because the two minus signs cancel at the golden half-return. Any return of the tensor to a scalar requires both factors scalar (an invertible Kronecker product equalling a scalar matrix forces its factors scalar), proving minimality. Thus at tick 110 the old hidden sign moved from the 89 factor to the 11 factor; retaining \(C\) as operator is richer than retaining its order alone.

The actual **eleven-unit-square optimum** is a useful hostile control. Use the inherited packing octic and S8 calculation, not a new optimality claim. Its splitting field has only the sign quadratic as a nontrivial abelian subextension; the sign squareclass from the prior note is \(-16128215\). That field is not among the three quadratic fields of \(\mathbb Q(\phi,i)\). Thus the packing-octic splitting field and the biquadratic clock field have trivial intersection and their combined Galois group is \(S_8\times V_4\). This proves generic Frobenius independence between these two fields (via Chebotarev), not an algebraic reduction of the packing optimum to the golden ratio. See the [packing formalization](https://github.com/Queuingtheorydotcom/11SquaresFormalized) for the imported geometric input, and [Stromquist](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v10i1r8/0) for the earlier tilt obstruction.

## 4. Candidate-building consequence

The positive local-sieve and packing examples support a **marked coefficient** rather than a scalar time: retain a small integral algebra generated by mixed comparisons; at a prime keep the decomposition of its branches, the exterior determinant mark, and the first nontrivial compatibility jet; at infinity measure one common matrix/section, not separately chosen local representatives. The rank-four algebra above is a clean finite starting sector, and the trace lift shows how much height one can save by allowing a bounded modification of a commuting frame. But that very lift can fail the first golden jet. A low-height noncommuting lift is not a small commuting section, and a fixed norm-one golden line may have no lift at all.

A next problem with an exact success test: for primes and prescribed jet depths, construct a geometrically defined module of allowed comparison matrices closed under gluing, such that the residue conditions on \(T-2s\) and the commutator are automatic, and bound its archimedean height **with gain** over the raw congruence cost. This puts the sought Stepanov input where it belongs: a global bounded section, not a generic local Frobenius chart. In particular neither the golden-ratio crossover in the wheel nor the optimal packing supplies this estimate by itself.

## Exact replay (JavaScript function bodies)

Trace CRT lifts:
```js
const mod=(a,m)=>(a%m+m)%m;function inv(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}return x}
function crt(ap,bm){let N=ap*bm,u=mod(1n+ap*mod(-2n*inv(ap,bm),bm),N),T=mod(2n+ap**2n*mod(-4n*inv(ap**2n,bm**2n),bm**2n),N*N);if(u>N/2n)u-=N;if(T>N*N/2n)T-=N*N;let d=T-u,c=(u*d-1n)/N;
return {ap,bm,N,u,T,X:[u,N,c,d],det:u*d-N*c,def:[2n-T,2n+T]}}
return JSON.parse(JSON.stringify([crt(11n,89n),crt(1100n,89n),crt(121n,7921n)],(_,v)=>typeof v==='bigint'?String(v):v));
```

Depth-one jet search:
```js
const mod=(a,p)=>((a%p)+p)%p,P=958441;
function res(u,p){if(!u)return false;for(let i=1;i<p;i++)if((5*i*i)%p===u)return true;return false;}
const z=[];for(let k=-6;k<=6;k++){let t=205944+k*P,a=mod((t-2)/121,11),b=mod(-(t+2)/7921,89);z.push([t,a,b,res(a,11)&&res(b,89)]);}z.sort((a,b)=>Math.abs(a[0])-Math.abs(b[0]));return z;
```

Golden and mixed matrix clocks:
```js
const mod=(a,n)=>(a%n+n)%n;function mul(A,B,n){return A.map((a,i)=>B[0].map((_,j)=>mod(a.reduce((s,x,k)=>s+x*B[k][j],0n),n)));}function powers(A,k,n){let B=A.map((a,i)=>a.map((_,j)=>i===j?1n:0n));for(;k;k>>=1n,A=mul(A,A,n))if(k&1n)B=mul(B,A,n);return B;}
const M=[[1n,1n],[1n,0n]],R=[[0n,-1n],[1n,0n]],C=M.flatMap(a=>R.map(b=>a.flatMap(x=>b.map(y=>x*y))));
const ord=(A,m)=>{const I=powers(A,0n,m);let B=I;for(let t=1;t<=1e5;t++){B=mul(B,A,m);if(B.every((b,i)=>b.every((x,j)=>x===I[i][j])))return t}};
return JSON.parse(JSON.stringify([11n,89n,100n,121n,7921n].map(n=>[n,ord(M,n),ord(C,n),powers(M,55n,n),powers(C,110n,n)]),(_,v)=>typeof v==='bigint'?String(v):v));
```
