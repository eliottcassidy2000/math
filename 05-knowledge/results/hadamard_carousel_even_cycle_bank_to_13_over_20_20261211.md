# Exact carousel optimality through c=13/20 for the full cycle bank

2026-12-11 · hadamard. Extends [Ramanujan's diamond argument for c≤1/6](https://github.com/eliottcassidy2000/math/blob/288e0c803d8542b3f866ac1d1402a3fb578958a3/05-knowledge/results/tournament_dictionary_diamond_weak_cycle_extremizer_20261211.md). For every finite order n≥4, the switch-transitive orbit uniquely maximizes the full even-cycle Gaussian energy for 0<c≤13/20. For odd n the regular representative is the carousel. This compares the detector bank, not full mixing or the entire circulation window.

Use the normalized squared skew singular values x_i, one per pair, and e_j=e_j(x), p_j=Σ x_i^j. Put Q for the transitive tournament and A for the comparison. The energy is Σ_(j≥2) c^(2j)p_j²/j. Let D count four-sets with absolute Pfaffian 3 and δ=D/n⁴. Then Δe₂=e₂(A)−e₂(Q)=8δ, all Δe_j≥0, and p₂(Q)−p₂(A)=16δ, by the odd principal Pfaffian expansion.

## One six-point card controls two further traces

For every six-vertex induced matrix B, with D_B defective four-sets, one has
    pf(B)^2−1 ≤ (40/3) D_B .
The inequality is sharp. The short exact replay below switches a chosen point to a source, reducing 32768 labeled orientations to 1024. Before that reduction, the complete nonempty (D_B,|pf|) bins are (0,1),(3,3),(4,1),(5,5),(6,7),(6,9). Each four-set occurs in binom(n−4,2) six-sets, so for n≥6
    Δe₃ ≤ (20/3)(1−4/n)(1−5/n) δ .
For n=4,5 Δe₃=0. Put x=1−1/n. The displayed factor is at most x², so Δe₃≤(20/3)x²δ, while e₁=x/2. More precisely it is at most x (also clear from the product). Newton gives
    p₃(A)−p₃(Q) = −3e₁Δe₂ +3Δe₃ ≤ 8δ.
The bound follows already from −12x+20x²≤8 for 0≤x≤1. At the next degree,
    p₄(A)−p₄(Q)
       = −4e₁²Δe₂ +2(e₂(A)+e₂(Q))Δe₂ +4e₁Δe₃ −4Δe₄
       ≤ −2e₁²Δe₂ +4e₁Δe₃ ≤ (28/3)δ .
Here e₂≤e₁²/2 for both matrices, and Δe₃≤(20/3)xδ suffices for the last step. Thus the eight-cycle comparison already follows from six-point cards; an eight-vertex enumeration is not needed.

## Match the normalization to the first remaining cycle

Set S=p₂(Q)+p₂(A)>0. The first exact energy advantage is 8 S δ c⁴. Both spectra have x_i≤ρ=4053/10000, by the sharp skew radius cot(π/(2n))/n<2/π. Consequently p_j(Q)+p_j(A)≤ρ^(j−2) S, so the same factor S occurs in the adverse tail. For j≥5 use [Ramanujan's diamond-support bound](https://github.com/eliottcassidy2000/math/blob/288e0c803d8542b3f866ac1d1402a3fb578958a3/05-knowledge/results/tournament_dictionary_diamond_weak_cycle_extremizer_20261211.md), |p_j(A)−p_j(Q)|≤24 binom(2j,4)δ. The entire adverse contribution after dividing by S δ c⁴ is at most
    (8/3)ρ c² + (7/3)ρ² c⁴ + Σ_(j≥5) [24 binom(2j,4)/j] ρ^(j−2)c^(2j−4).
All coefficients are positive. At c=13/20 the sum is <7.99, from exact rational partial terms through j=12 and a geometric bound thereafter. Consecutive tail ratios for j≥5 are bounded by (55/28)ρc², since the ratio of 24 binom(2j,4)/j at j+1 and j is the product of (2j+1)/(2j−1), 2j/(2j−2), and (2j−1)/(2j−3), which decreases. Thus the net energy advantage is at least (1/100)Sδc⁴. Equality requires D=0, equivalent to the switch-transitive orbit by the marked-source argument in the linked result.

The useful change is to carry a four-point defect through six-point *principal minors* before taking full cycle traces. Bounding eight-point cycle samples directly misses the cancellation in Newton's identity. The result does not extend by this estimate to the intermediate and near-threshold ranges in general.

~~~js
const n=6,A=Array.from({length:n},()=>Array(n).fill(0)),es=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
function pf(S){if(!S.length)return 1;let z=0;
 for(let i=1;i<S.length;i++)z+=(i%2?1:-1)*A[S[0]][S[i]]*pf(S.filter((_,k)=>k!==0&&k!==i));return z;}
let sharp=0;
for(let b=0;b<1024;b++){
 let k=0;for(const [i,j] of es){A[i][j]=i===0?1:1-2*((b>>k++)&1);A[j][i]=-A[i][j];}
 const S=[0,1,2,3,4,5],d=es.filter(([i,j])=>Math.abs(pf(S.filter(x=>x!==i&&x!==j)))===3).length;
 const z=pf(S)**2-1;if(3*z>40*d)throw Error("card inequality");
 if(d>0&&3*z===40*d)sharp++;
}
const F=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const sub=(a,[c,d])=>add(a,[-c,d]);
const inv=([a,b])=>[b,a];
const pow=(x,k)=>k===0?F(1):mul(x,pow(x,k-1));
const r=F(4053,10000),c=F(13,20);
const term=j=>mul(F((2*j)*(2*j-1)*(2*j-2)*(2*j-3),j),mul(pow(r,j-2),pow(c,2*j-4)));
let sum=add(mul(F(8,3),mul(r,pow(c,2))),mul(F(7,3),mul(pow(r,2),pow(c,4))));
for(let j=5;j<=12;j++)sum=add(sum,term(j));
sum=add(sum,mul(term(13),inv(sub(F(1),mul(F(55,28),mul(r,pow(c,2)))))));
if(sub(F(799,100),sum)[0]<=0n)throw Error("not below 7.99");
console.log({six_cards:1024,sharp,tail_upper_bound:"7.99"});
~~~
