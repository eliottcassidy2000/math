# Fourteen-slot phase completion for five cubic families

The [fourteen-distinct tetrahedral interval](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md) extends to every prescribed sufficiently large height in each of the five families of the [affine moment dictionary](https://github.com/eliottcassidy2000/math/blob/b4ad7daf6023fd82fdda1e2f138837ad6c0abc8d/research/pollock-fixed-height-octahedral-cubic-rails-from-tetrahedral.md), without a fifteenth selector slot. The five families are shifted tetrahedra, octahedra, cubes, icosahedra and dodecahedra. This is a uniform bank construction, not a claimed improvement over the best unrestricted bounds. Moments are fixed in each chart, not jointly fixed across charts.

## A reflected pair with a half-step option

Take H large and even, d=4H+2, m=20H+h, R=160H²+8j with bounded integer h,j and j≥0. Use the moving pair (m+d−t,m+d+δ+t), with 1≤t≤H, δ∈{0,1}; and three reflected pairs at each of m+1 and m. Let q=t(t+δ), and let the two triple square sums be η and R−q−η. Compared with zero offsets, the moving pair adds 2q to the square moment and (m+d+δ/2)q to the shifted tetrahedral total. It follows that
```
S=14m+2d+6+δ,
Q=(m+d)²+(m+d+δ)²+6(m+1)²+6m²+2R,
J=C+(d+δ/2)q+η,
C=F(m+d)+F(m+d+δ)+6F(m+1)+6F(m)+mR.
```
The first moment is now odd in the half-step chart. This is the same integer/half-integer reflection principle as the [constant-slot two-rail bank](https://github.com/eliottcassidy2000/abstract-structures/blob/c300cf8e712b325942402800ed38ba68a4c362be/abstract-concepts/half-step-center-moment-correction-bank.md), used here to change the output residue rather than to increase the number of choices.

Permit 70H²≤η≤140H². Both triple norms are comparable to H². For output residue y=0,…,7, choose the indicated t and η classes modulo 8:
```
δ=0  t: 1 2 0 0 1 0 0 1      η: 6 1 2 3 2 5 6 5
δ=1  t: 1 3 0 0 2 0 0 3      η: 3 3 2 3 5 5 6 1
```
Since q changes by a multiple of 16 when t increases by 8 for δ=0 and by a multiple of 8 for δ=1 (in the latter case its half increases by 8t+36, so the half-step term can change residue by 4), **use t modulo 16 for δ=1**. To retain overlap, instead take η in [8H²,150H²] for both charts. The upper norm remains ≥9H²−O(H); η is always ≥8H². At step 16 the coarse increment is at most (d+1/2)(32H+16)=128H²+O(H), less than 142H²−8. Thus in each column the step-eight η intervals overlap. The first positive t is ≤16 and the last is ≥H−15; a common subinterval across columns is
```
[C+9H², C+d(H−16)²+149H²]
```
for all sufficiently large H. Its length is 4H³+O(H²). The table places both triple norms in {1,2,3,5,6} modulo 8. Distinctness follows by the same forbidden-magnitude argument as for the original bank, or directly: the [Gauss–Siegel lower estimate as used by Kurlberg and Ueberschär](https://people.kth.se/~kurlberg/eprints/arithmeticscars.pdf#page=13) gives ≫ε N^(1/2−ε) ordered three-square representations for these residues. Prescribing any one of a bounded set of absolute coordinates leaves a binary two-square equation; coincident absolute coordinates leave x²+2y²=N. Each excludes Oε(N^ε) representations by the divisor bound in the Euclidean rings Z[i] and Z[√−2] (zero remainder gives at most one choice for the remaining pair). Choose the fine star first avoiding the moving pair, then the balancing star avoiding all previous indices, and exclude zero in both. All shifted indices remain positive, since the square radii are below 13H for large H and all centers are ≥20H−O(1).

## No extra slot to complete the residues

For octahedra and cubes the totals are 4J+S and 6J+S. Changing δ chooses parity; shifting h in 0,…,P/2−1 at the chosen δ spans all residues of that parity modulo P=4 or 6, since gcd(14,P)=2.

For icosahedra and dodecahedra take δ=0. Their totals are 15J+(7S−5Q)/2 and 27J+(11S−9Q)/2. In each case settle the lower modulus K=5 or 9 with h=0,…,K−1: the affine offset equals S modulo K and 14 is invertible modulo K. Now take j=0,1,2. Raising j by one moves the offset by −8K and leaves S fixed, cycling exactly the three classes above the chosen residue modulo K. The residue schedule as H varies can be fixed by passing to H in one arithmetic progression, for example H≡0 mod 108: all S and Q relevant here are then constant in the necessary moduli for each chosen chart.

For each residue progression of each family, the left endpoints are eventually increasing cubic polynomials in H, with successive left endpoints O(H²) apart on that fixed arithmetic progression of H, while the intervals have cubic length. They therefore overlap and exhaust a tail of the required residue. There is no conclusion for five tetrahedra or seven octahedra.

## Exact residue replay

```js
const replay = ()=>{
const A=[1,2,3,5,6], ts=[[1,2,0,0,1,0,0,1],[1,3,0,0,2,0,0,3]], es=[[6,1,2,3,2,5,6,5],[3,3,2,3,5,5,6,1]], mod=(x,d)=>((x%d)+d)%d;
let checks=0;
for(let H=2;H<=108;H+=2)for(let par=0;par<2;par++)for(let h=0;h<9;h++)for(let j=0;j<3;j++){
const m=20*H+h,d=4*H+2,R=160*H*H+8*j,S=14*m+2*d+6+par,Q=(m+d)**2+(m+d+par)**2+6*(m+1)**2+6*m*m+2*R;
if(h===0&&j===0)for(let y=0;y<8;y++){const t=ts[par][y],e=es[par][y],q=t*(t+par);if(mod(d*q+par*q/2+e,8)!==y||!A.includes(e)||!A.includes(mod(R-q-e,8)))throw Error("star");checks++;}
if(par===0){for(const [P,K,U] of [[15,5,7],[27,9,11]]){if(mod((U*S-K*Q)/2,K)!==mod(S,K))throw Error("offset");for(let w=0;w<P;w++){const full=new Set();for(let x=0;x<K;x++)for(let z=0;z<3;z++){const sx=S+14*(x-h),qx=Q+2*S*(x-h)+14*(x-h)**2+16*(z-j);full.add(mod((U*sx-K*qx)/2,P));}if(!full.has(w))throw Error("phase");checks++;}}}
}
return checks;
};
console.log(replay()); // 62100
```
