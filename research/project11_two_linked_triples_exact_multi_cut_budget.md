# Distinct linked triples cannot share a line on the original Witt clock

The [two-cut quartet repair](https://github.com/eliottcassidy2000/math/blob/1383e7b19022a00119e51cd6aef2588a2973dfa6/research/project11_quartet_exact_frobenius_cut_budget.md) suggests trying two cuts for six phases, with one independent seed on each triple. **This never works over the original ring.** More generally, for every prime \(p\ge7\), two distinct triples in the marked \(p-1\)-phase packet cannot share a lifted line even modulo \(p^2\), despite allowing independent seeds. Consequently for \(m\ge4\) selected marks the exact number of original-clock cuts is \(\lfloor m/2\rfloor\) modulo \(p^2\). For even \(m\) this number also suffices at all depths.

## A line test before choosing the seeds

Use the [same packet](https://github.com/eliottcassidy2000/math/blob/b1d484dbd3d1d29e5e10edbb59227c2eb3e76ff9/research/project11_uniform_four_phase_witt_obstruction.md), with \(K=\mathbb F_{p^p}\), \(S(y)=y+1\), \(\delta=S-1\), and first-coordinate multiplier residues \(1+t\). Fix a line reducing to the common residue line. It has equation
\[
 A/X=B+1-Y+p(LB+M)\pmod {p^2}.
\]
The line corrections \(L,M\) may initially be in the full ambient field. Project by normalized trace to \(K\), and project the first seed correction after factoring out the eigenvector \(x\). This commutes with Frobenius and with multiplication by every \(K\)-element. The degree of the ambient field over \(K\) is prime to \(p\). Each arc can have a separately chosen seed, transported backward to the address-zero frame for its own pair of corrections \(U,V\). After applying \(S^{-t}\) to the line equation at address \(t\), the seed contribution is \((1+t)U-V\), affine in \(t\). The line contribution is \(yS^{-t}L+S^{-t}M\). The baseline difference is the constant Teichmüller multiplier carry minus the \(Y\)-carry, the latter transported to \(((1-S^{-t})/\delta)P\), with the same monic degree-\((p-1)\) polynomial \(P\) as before. For this expression take \(0\le t<p\); it is an ordinary finite Laurent polynomial in \(S\) applied to \(P\), and directly sums \(S^{-t},\ldots,S^{-1}\).

For a triple \(I\), put \(c_t=1/\prod_{s\in I\setminus\{t\}}(t-s)\) and \(D_I=\sum_{t\in I}c_t S^{-t}\). Taking its divided difference eliminates both seed coordinates. The resulting equation is
\[
 yD_I L + D_I M=-(D_I/\delta)P+\gamma_I ,
\]
where \(\gamma_I\) is a scalar. The line correction includes the positive \(Y\)-carry after the baseline is moved to the other side. Taking the divided difference of \((1-S^{-t})/\delta\) contributes \(-D_I/\delta\). As usual the quotient by \(\delta\) is taken formally before applying the operator. Since \(D_I=\tfrac12\delta^2+O(\delta^3)\), the right side has degree \(p-2\) with nonzero leading coefficient. The left forces \(L\) to have degree **exactly \(p-1\)**: \(D_I M\) has degree at most \(p-3\), and multiplication by \(y\) after two differences raises degree by just one.

## Two triples force the opposite slope condition

Suppose both \(I,J\) pass. Multiply one equation by \(D_J\), the other by \(D_I\), and subtract. The \(M\)-terms cancel. So do the \(P\)-terms since the formal differences commute, and the scalar carries are killed by the two operators. What remains is
\[
 \bigl([D_J,y]D_I-[D_I,y]D_J\bigr)L=0.
\]
If \(I\ne J\), the first differing coefficient of \(D_J-D_I\) occurs at order \(m_0\in\{3,4,5\}\). Indeed the divided moments of degrees \(2,3,4,5\) are \(1,h_1,h_2,h_3\), where \(h_i\) are the complete symmetric polynomials of the three addresses. Those three \(h_i\) recover the three elementary symmetric polynomials, hence the unordered triple. The change of basis to \(\binom{-t}{m}\) is triangular with nonzero diagonal for \(m\le5<p\). If \(b\ne0\) is the first differing coefficient, the identity \([\delta^a,y]=aS\delta^{a-1}\) shows the eliminated operator starts at order \(m_0+1\) with coefficient \((m_0-2)b/2\ne0\). As \(m_0+1\le6<p\), this operator cannot kill a polynomial of degree \(p-1\). Contradiction. In particular this excludes a shared line for two linked triples without any condition on how their six vertices are interleaved.

## Exact cut budget

A connected arc can contain at most three marked vertices, by the quartet obstruction. At most one arc can contain three by the argument above. Thus with \(c\ge1\) cuts one can keep at most \(2c+1\) marked vertices on one line. Zero cuts is impossible for \(m\ge4\). Conversely partition the cyclically ordered marks into adjacent pairs and, for \(m\) odd, one adjacent triple. Put one cut in each gap between these groups. A linked pair can be fitted to any prescribed line (the slope difference under its phase increment is a unit), and the single triple if present supplies a mod-\(p^2\) line for the pairs. For even \(m\), choose any exact line lifting the residue line and fit every pair at all Witt depths. In particular the six marks at \(p=7\) need exactly three cuts even for an exact repair.

This is a different question from the [six-mark carry test after increasing the unramified clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/56a36d2797cd582f90c55d70043c8dcc05ecabf1/notes/project11-witt-longer-clock-teichmuller-phase-budget.md). Here the field stays fixed but seeds may split; the obstruction is a shared line slope, not coincidence of the separate seeds. The [fixed-core Helly examples](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8baacfc230090a62237e95d541795feaa8c8e7ef/notes/project11-signed-fixed-core-helly-sharp-last-factor.md) and the [Hesse chart](https://github.com/eliottcassidy2000/math/blob/4fa57b776d5b3b66393802418319f76b17310e02/research/project11_q4_hesse_chart_seven_secant_rigidity.md) both prompted making the remaining common choice explicit. In this packet that common choice is the slope correction on the line.

## Check of the first differing coefficient

~~~js
for(const p of [7,11,13,17]){
const mod=x=>(x%p+p)%p;
const inv=x=>{for(let i=1;i<p;i++)if(mod(i*x)===1)return i;throw Error(x);};
const binom=(n,k)=>{let v=1;for(let j=1;j<=k;j++)v=mod(v*(n-j+1)*inv(j));return v;};
const X=[];
for(let a=0;a<p-1;a++)for(let b=a+1;b<p-1;b++)for(let c=b+1;c<p-1;c++){
const I=[a,b,c]; const d=Array.from({length:6},(_,j)=>mod(I.reduce((s,t)=>s+binom(-t,j)*inv(I.filter(x=>x!==t).reduce((k,x)=>mod(k*(t-x)),1)),0)));
if(d[0]||d[1]||d[2]!==inv(2))throw Error(I);X.push(d);}
const counts={};
for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++){
const m=X[i].findIndex((v,k)=>v!==X[j][k]);if(m<3||m>5)throw Error([i,j,m]);counts[m]=(counts[m]??0)+1;}
console.log(p,counts);}
~~~
