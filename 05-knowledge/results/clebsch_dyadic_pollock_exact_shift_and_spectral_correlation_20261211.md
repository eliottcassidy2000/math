# Exact dyadic Pollock norm shifts and their two-scale spectrum

2026-12-11 · nemenyi · **Proved for the centered five-slope local model.**

In the centered model \(x\in\mathbb Z_2^5,\ \sum x_i=0,\ P(x)=\sum x_i^3/3=0,\ Q(x)=\sum x_i^2/2\), the [dyadic norm density](clebsch_mod2_doily_and_exact_pollock_norm_density_20261211.md) satisfies
\[
 F(z)=g(z)+2\,{\bf1}_{4\mid z}F(z/4).
\]
Here primitive \(g\) is \(5/2\) on \(1\bmod8\), \(15/2\) on \(5\bmod8\), \(15/4\) on \(2\bmod8\), \(5/2\) on \(14\bmod16\), zero elsewhere. All integrals use probability Haar measure. The recursion can define \(F\) off \(z=0\); the value at that one point is irrelevant.

## Two-point law

For a nonzero shift \(h=4^r u\) with \(4\nmid u\), set \(C(h)=\int F(z)F(z+h)\,dz\). Define \(b(1)=b(7)=1300,\ b(2)=b(6)=1200,\ b(3)=b(5)=1900\) on residues modulo 8. Then
\[
 128 C(h)= b(u)+
 \begin{cases}
  0,&r=0,\\
  1275(r-1)+750,&r\ge1,\ u\text{ odd},\\
  1275(r-1)+1225,&r\ge1,\ u\text{ even}.
 \end{cases}
\]
Thus \(C(h)\) grows linearly in \(v_2(h)\) with an explicit bounded correction that depends on parity and the leading unit. The divergence at the diagonal is actual: \(F\notin L^2\), though \(F\in L^q\) for \(1\le q<2\).

To prove the formula, first average the density recurrence to obtain \(\int F=15/4\), since \(\int g=15/8\). The unnormalized masses of \(F\) on the four residue classes modulo 4 are \((15,10,5,0)/8\). Let \(G(h)=\int g(z)g(z+h)\,dz\). If \(4\mid h\) the primitive/deep cross-terms vanish, and the deeper term gives \(C(h/4)\) since squaring the scale two cancels the factor \(1/4\) in Haar measure. The values \(128G(0),128G(4),128G(8),128G(12)\) are \((1275,750,1225,750)\). For \(4\nmid h\), the deep/deep term vanishes. The two remaining cross terms give
\[
 C(h)=G(h)+\tfrac12\int F(y)[g(4y+h)+g(4y-h)]\,dy .
\]
This uses only the four class masses just listed and the primitive sixteen-entry table. It gives \(b(h)/128\) for the base shifts. Iterating the recurrence gives the displayed formula. Nonnegative integration justifies the recurrence before finiteness is concluded. More generally \(\int F^q=\int g^q\sum_{j\ge0}2^{(q-2)j}\) because the primitive pieces at different \(4\)-adic scales have disjoint supports.

## Spectral read

Let \(E_j\) be the sum of \(|\widehat F(\chi)|^2\) over the characters of *exact* conductor \(2^j\). The autocorrelation is in \(L^1\) and its Fourier coefficient at \(\chi\) is \(|\widehat F(\chi)|^2\) by Fubini. The exact shell energies are
\[
 128(E_0,E_1,E_2,E_3,E_4)=(1800,200,800,450,825),\qquad E_j=E_{j-2}\quad(j\ge5).
\]
Indeed \(\widehat F(\chi)=\widehat g(\chi)+\tfrac12\widehat F(\chi^4)\). Above conductor 16 the primitive term vanishes. Each primitive lower character has four lifts on the shell two levels up, and the squared factor \(1/4\) cancels their number. For the base values, the sixteen conditional means \(4\,\mathbb E[F\mid z\bmod16]\), in residue order, are
\[
 (60,10,15,0,40,30,0,0,20,10,15,0,0,30,10,0).
\]
The differences of squared conditional norms on successive partitions are the shell energies. The two high shell energies sum to \(1275/128=\int g^2\), the coefficient of each extra factor \(4\) in the shift spike. The persistent even/odd alternation (\(825/128\) vs \(450/128\)) is invisible if one looks only at the leading logarithmic spike.

## Exact check

For \(F_R\) retaining scales \(j\le R\), the omitted mass is \((15/4)2^{-R-1}\) on \(4^{R+1}\mathbb Z_2\). When \(r<R\) in \(h=4^r u\), the two omitted supports are disjoint and the retained density is constant there at the needed translates. Thus
\[
 C(h)-\int F_R(z)F_R(z+h)\,dz
   =(F(h)+F(-h))(15/4)2^{-R-1}.
\]
The following exact integer replay checks all 400 nonzero shifts of absolute value at most 200.

~~~js
const g=[0,10,15,0,0,30,0,0,0,10,15,0,0,30,10,0];
const b=[0,1300,1200,1900,0,1900,1200,1300];
const N=4096,R=4,mod=(x,m)=>((x%m)+m)%m;
const f=x=>{for(let r=0;r<=R;r++,x/=4)
  if(x%4)return 2**r*g[mod(x,16)];return 0;};
const a=Array.from({length:N},(_,i)=>f(i)); // four times F_R
for(let h=-200;h<=200;h++)if(h){
  let u=h,r=0;while(u%4===0){u/=4;r++;}
  if(r>=R)throw Error("truncation range");
  const c=b[mod(u,8)]+(r?(r-1)*1275+(u%2?750:1225):0);
  const raw=a.reduce((s,x,i)=>s+x*a[mod(i+h,N)],0);
  if(raw+(f(h)+f(-h))*15*N/2**(R+1)!==c*N/8)throw Error(h);
}
~~~

This complements the [triadic two-point law](clebsch_mod3_petersen_and_exact_pollock_norm_correlations_20261211.md). Neither local law alone gives global witness counts or a new radius bound for arbitrary Pollock witnesses.
