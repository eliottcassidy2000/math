# Flat wall and tick rounding: exact fourth term and a quota switch

For the [Artin wall-plus-tick model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/128311ff2bd7b7a22b51bd6c5cbb29f25a146a0f/sources/fermat-artin-snapped-mesh-and-mandatory-wall-price.md), take the flat envelope on [0,1], rational strip masses α_i, and R² ticks. On each admissible residue class of R, the optimal cost is eventually **exactly** 1/R+C₃/R³+C₄/R⁴. The tick grid can change which strip receives a bin, not just add to the cost of a fixed allocation.

For r_i bins in strip i set δ_i=r_i−Rα_i and k_i=floor(−δ_i/α_i). Minimize lexicographically
```
C₃ = Σ[−α_i k_i(k_i+1) − (2k_i+1)δ_i],
C₄ = −Σ δ_i k_i(k_i+1).
```
The offset coset is fixed on each residue class, and no later coefficient can break a remaining tie.

**Proof.** Strip i has K_i=R²α_i ticks. At fixed r_i integer convexity forces widths floor(K_i/r_i) and ceil(K_i/r_i). With lower width a_i their squared lengths sum to (2a_i+1)K_i−a_i(a_i+1)r_i. For each bounded offset, a_i=R+k_i eventually, even at an integer boundary: the exact difference K_i/r_i−(R−δ_i/α_i) is δ_i²/[α_i(Rα_i+δ_i)]≥0. Expand the integer sum and divide by R⁴; Σδ_i=0 cancels the second-order term. A rounded quota trial gives 1/R+O(R⁻³); the within-strip continuous lower bound is Σα_i²/r_i=1/R+Σδ_i²/(R²r_i). Thus all optimal offsets are bounded. Finitely many exact polynomials compete, proving the eventual lexicographic rule.

**A switch with four strips.** Take α=(1,1,10,33)/45 and R=45m+15. Without ticks the optimum allocates (m,m,10m+3,33m+12); with ticks it eventually allocates (m,m,10m+4,33m+11). The snapped pairs (45C₃,45C₄) are (544,7140) and (540,7020), respectively. The exact weighted wall-only quadratic scores, after common scaling, are 176175 and 178200, in the opposite order. The continuous bound on the third coefficient excludes every other offset when 45C₃≤544. Thus the exact eventual snapped cost is 1/R+12/R³+156/R⁴.

In the single-wall example α=1/4 on R=2 mod 4, the two nearest quotas have the same third coefficient 3/2. Their fourth coefficients are −1 for the upper left quota and +3 for the lower one. This is an exact flat scalar tie breaker, not a replacement for the Lean arithmetic mesh.

~~~js
const A=[1n,1n,10n,33n],q=45n,r=15n,B=A.map(a=>r*a/q),P=A.reduce((a,b)=>a*b);
const floor=(a,b)=>a>=0n?a/b:(a-b+1n)/b;
const out=[];
for(let i=-4n;i<=4n;i++)for(let j=-4n;j<=4n;j++)for(let k=-4n;k<=4n;k++){
 const n=[B[0]+i,B[1]+j,B[2]+k,0n];n[3]=r-n[0]-n[1]-n[2];
 const D=n.map((v,i)=>q*v-r*A[i]),W=D.reduce((s,d,i)=>s+d*d*(P/A[i]),0n);
 if(W>544n*P)continue;
 const z=D.map((d,i)=>floor(-d,A[i]));
 const T=D.reduce((s,d,i)=>s-A[i]*z[i]*(z[i]+1n)-(2n*z[i]+1n)*d,0n);
 const F=-D.reduce((s,d,i)=>s+d*z[i]*(z[i]+1n),0n);
 out.push([n,T,F,W].flat().join(","));
}
if(String(out)!=="0,0,3,12,544,7140,176175,0,0,4,11,540,7020,178200")throw Error(out);
~~~
The replay's bound is safe: W≤544P gives |δ_i|²≤544 A_i/45²<9 for all four masses. Thus the displayed range includes every contender.
