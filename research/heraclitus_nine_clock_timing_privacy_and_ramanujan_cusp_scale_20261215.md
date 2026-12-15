# What timing metadata can recover from the alternating nine-clock return

A nine-clock state is a perfect matching of six tags, three per shore. A switch replaces two edges by either of their two alternative pairings, uniformly. Start at a fixed clean matching, condition on leaving the clean class, and stop at the first clean return. L is the number of mixed states visited. As in the longer-excursion discussion [on main](https://github.com/eliottcassidy2000/math/blob/7ec928abed329aabe5f231fe527854cb197ac79e/research/marked-matching-longer-excursion-collision-and-mixing-scale.md), distinguish tag-pair readouts from the shore projection.

The independent [folded-time calculation](https://github.com/eliottcassidy2000/math/blob/bd78dd50de429c59397b2fc8d38d971fff090af6/research/pairing-clock-folded-time-and-two-mixed-state-law.md) also gives the exact parity and modular cases. The extension here is arbitrary records, noisy parity, and the optimum under a timing-privacy constraint.

## Exact loss for a partial duration record

Let Z be any deterministic or randomized record obtained from L alone. Compare (Z, return matching) to the experiment with the same marginal Z and an independent uniform clean matching. The exact total variation is
```
(1/3) E |E[ (−1/2)^(L−1) | Z ]|.
```
It is also exactly the variation in (Z, did one specified original pair survive?). Different Z may require opposite signs in the optimal test. The calculation identifies the entire distributional difference for this binary decision, not an inverse recovering the permutation.

Consequences:
- No timing gives 1/12. Exact duration, or only its parity, gives 1/6.
- Recording L mod q leaves 1/6 when q is even. When q is odd it gives (1/6)(1−3^−q)/(1+3^−q). Thus q=3 gives 13/84, close to full parity but not exact.
- If parity is independently flipped with probability ε≤1/2, the variation is max(1/12,(1−2ε)/6). There is a real threshold at ε=1/4: noisier timing gives no improvement over no timing.

More generally, impose a timing-privacy constraint: for any two durations, the probabilities of every event of Z differ by at most a factor exp(α) in either direction. The largest possible observable variation is **max(1/12,tanh(α/2)/6)**. Binary randomized response on parity attains it; below α=log 3 no allowed channel helps. This is an exact tradeoff for this finite clock, not a claim about public or private communications.

## Proof

Let H be the clean-to-mixed 0/1 incidence and Q the mixed-to-mixed adjacency. The row sums are 3 for H and 4 for Q; two clean states border each mixed state. Thus L is geometric with success probability 1/3. At fixed L=ℓ the return kernel is H/3 · (Q/4)^(ℓ−1) · Hᵀ/2. The finite incidence calculation below verifies Q(3Hᵀ−J)=−2(3Hᵀ−J), so the centered law is the same signed vector at every length, scaled by (−1/2)^(ℓ−1). At length one its deviations are +1/3 at the initial permutation, zero at the three transpositions, and −1/6 on each 3-cycle. Any fixed original pair distinguishes the support of the positive part from the negative part. Conditioning on Z simply averages the scalar coefficient, proving the formula.

The signed total-variation masses at odd and even L are +1/8 and −1/24, since their unsigned contribution at length ℓ is (1/9)3^(1−ℓ). Summing by residue geometric series gives the modulo law. For privacy write P₊,P₋ for the laws of Z mixed over each parity using these unsigned weights. They obey the same two-sided multiplicative factor t=exp(α) by averaging. For any event used as positive decision, its two probabilities (p,q) satisfy p≤tq, 1−q≤t(1−p), and their reverse inequalities. Maximizing (3p−q)/24 gives either the whole space (since the positive signed total is 1/12) or p=t/(1+t), q=1/(1+t); the other polygon corners cannot improve the maximum. In the latter case the total variation of the two experiments is twice that maximum minus 1/12, i.e. (1/6)(t−1)/(t+1). Parity randomized response realizes the corner.

## Arithmetic comparison: two different reasons a leading read misleads

The old [chirality/Pell π approximation work](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chord_pell_heegner_pi_divisor_records_20261205/README.md) and [Zagier's modular-form account](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=74) motivate a numerical control. For the class-number-one points of discriminants −19 and −163, the singular moduli are −96³ and −640320³. Let C_D=a_D³+744 and π̂_D=log(C_D)/√D. For both D we have the same explicit positive residual band:
```
196628 < C_D² √D (π̂_D − π) < 197141 .
```
Indeed let z=exp(−π√D)<2·10^−6. With F(q)=qj(q)=E₄(q)³∏(1−qⁿ)^−24, the coefficients are nonnegative and F(0.01)<128: bound σ₃(n)≤n⁴ to get E₄(0.01)<4 and the product by exp(24r/(1−r)²)<2 at r=.01. The tail of j(−z) after −1/z+744−196884z has absolute value strictly less than 128·10⁶ z² by the majorant. Thus u=C_D z−1 lies between 196628 z² and 197140 z², and u<10^−6. Apply u/(1+u)≤log(1+u)≤u to z^−2(1+u)²log(1+u) to get the band. The two discriminants have the same normalized coefficient scale, but very different absolute errors because C_D is squared in the denominator. This is a *cusp-tail* control, not the alternating-sign cancellation of the clock.

Likewise the archive's −1/12 zeta value is not the negative of a clock distance by any identification here. In the clock the 1/12 is a positive distance obtained from geometric averaging; in modular normalization the power q^(1/12) in η² records the leading cusp exponent. The retained coefficients, as opposed to the shared numeral, explain what survives each projection.

## Exact finite replay

```js

function all(L){if(!L.length)return [[]];return L.slice(1).flatMap(j=>all(L.slice(1).filter(i=>i!==j)).map(M=>[[L[0],j],...M]));}
const E=all([0,1,2,3,4,5]),C=E.filter(A=>A.every(([i,j])=>i<3&&j>=3)),M=E.filter(A=>!C.includes(A));
const edge=(A,B)=>Number(A.filter(x=>B.some(y=>String(x)===String(y))).length===1);
const H=C.map(c=>M.map(m=>edge(c,m))),Q=M.map(x=>M.map(y=>edge(x,y)));
if(H.some(v=>v.reduce((a,b)=>a+b)!==3)||Q.some(v=>v.reduce((a,b)=>a+b)!==4)||M.some((_,j)=>H.reduce((a,v)=>a+v[j],0)!==2))throw Error("counts");
for(let i=0;i<6;i++)for(let j=0;j<9;j++) if(Q[j].reduce((a,q,k)=>a+q*(3*H[i][k]-1),0)!==-2*(3*H[i][j]-1))throw Error("alternating projection");
const D=H.map(a=>H.map(b=>a.reduce((sum,x,j)=>sum+x*b[j],0)-1));
for(let i=0;i<6;i++){const p=C[i][0];for(let j=0;j<6;j++){const hit=C[j].some(y=>String(y)===String(p));if((D[i][j]>0&&!hit)||(D[i][j]<0&&hit))throw Error("named event");}
if(D[i].reduce((s,x)=>s+Math.abs(x),0)!==4)throw Error("TV");}

```
