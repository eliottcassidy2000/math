# A sharp growth threshold for one CRT-marked Pollock scale

The [CRT-marked sparse ladder](https://github.com/eliottcassidy2000/math/blob/158a53c0c453d46a1062818ce62121a4e53fd43a/research/pollock-six-slot-fiber-ladders-and-crt-marked-scale.md) permits one physically shared dilation at each rung. Here is an exact criterion on a prescribed sequence of CRT moduli, not a condition stated in terms of the unknown future interval lengths.

Fix a moment block of width W>0 and largest gap g>0. At rung j=0,1,… prescribe an arbitrary residue modulo the positive integer P_j, and require one positive scale d_j in that class with g d_j³≤L_j. The interval update is L_(j+1)=L_j+W d_j³. Put ρ=(1+W/g)^(1/3). The following are equivalent:

1. Some sufficiently large initial interval permits the recurrence indefinitely for **every** sequence of the prescribed residue choices.
2. Σ_(j≥0) P_j/ρ^j is finite.

When these hold, greedy largest-scale choices from a sufficiently large seed preserve L_j=Θ(ρ^(3j)) uniformly over the residues. If the sum diverges, an adversarial schedule defeats every finite seed. The adversary may depend on the seed, which is enough for this quantifier. This does not forbid particularly friendly residue schedules at the same moduli.

## Proof

Let A_j=L_j^(1/3), X_j=A_j/g^(1/3), C=W/g and F(y)=(1+C y³)^(1/3). The greedy update is A_(j+1)=A_j F(d_j/X_j), and F(1)=ρ. If X_j≥P_j every residue has a positive representative no larger than X_j; its largest such representative misses X_j by less than P_j. Since 0≤F′≤C on [0,1],
```
A_(j+1) ≥ ρ A_j − C g^(1/3) P_j.
```
Normalize by ρ^(j+1). If the stated series converges, choose A_0 larger than (C g^(1/3)/ρ) times the whole series plus g^(1/3) sup_j(P_j/ρ^j), with positive slack. Induction then verifies X_j≥P_j at every rung and gives a positive uniform lower bound on A_j/ρ^j. The upper bound A_j≤ρ^j A_0 is immediate.

Conversely, if floor(X_j)<P_j the adversary can already choose an empty residue. Otherwise the worst largest representative is floor(X_j)−P_j+1, achieved by one residue. Hence X_j−d_j≥P_j−1. For 0≤y≤1,
```
ρ−F(y) = C(1−y³)/(ρ²+ρF(y)+F(y)²) ≥ C(1−y)/(3ρ²).
```
After normalization the adversary loses at least a fixed positive multiple of (P_j−1)/ρ^j from the normalized radius. The divergent series forces eventual failure. For a given residue sequence greedy choices dominate any other scales by monotonicity of the largest feasible representative with interval length, so no alternative choice can evade that schedule.

Thus P_j≈B^j provides uniform gluing for B<ρ but not at or above ρ. At the boundary P_j≈ρ^j/(j+1)^α, the exact cutoff is α>1. On the [8-slot block of radix 1886/3](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md), the critical growth factor per rung for a shared modulus is (1886/3)^(1/3). This is a sharp statement about the fixed-block recurrence, not about arbitrary Pollock representations or a cross-prime chart.

## Exact replay (Node.js)

```js
const rt=x=>{let a=0n,b=1n;while(b**3n<=x)b*=2n;while(b-a>1n){const m=(a+b)/2n;if(m**3n<=x)a=m;else b=m;}return a;};
const worst=(X,P)=>X<P?0n:X-P+1n;
let checks=0;
for(let X=1n;X<=100n;X++)for(let P=1n;P<=40n;P++){
 let v=X;
 for(let r=1n;r<=P;r++){
  const d=r>X?0n:r+P*((X-r)/P);
  if(d<v)v=d;
 }
 if(v!==worst(X,P))throw Error("worst-residue law");checks++;
}
function run(L,g,w,P,N){
 for(let j=0;j<N;j++){
  const d=worst(rt(L/g),P(j));if(!d)return j;
  L+=w*d**3n;
 }
 return N;
}
const slow=j=>1n<<BigInt(Math.floor(j/2)),critical=j=>1n<<BigInt(j);
const hits=[8n,64n,512n,4096n].map(L=>[run(L,1n,7n,slow,300),run(L,1n,7n,critical,300)]);
if(hits.some(([a,b])=>a!==300||b>=300))throw Error("threshold examples");
console.log({checks,hits});
```
