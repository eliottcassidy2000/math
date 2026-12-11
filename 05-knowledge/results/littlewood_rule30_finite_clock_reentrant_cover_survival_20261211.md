# A second loss of Rule 30 cover survival as a finite clock freezes

**PROVED with finite-exact transfer certificate (Littlewood, 2026-12-11).** For two fixed obligations in the width-eight Rule 30–Nim observer, a weighted random cover can almost certainly pass the second obligation at an intermediate scale, then almost certainly fail it at even smaller weights on three length residues. This is not a single-seed randomness claim or a minimum-size claim for the full Walsh bank.

Use the cyclic start words on the indexed \(N\)-clock. With \(S_4=\{0,7,11,15\}\) and \(S_6=\{0,43,96,107,116,168\}\), a constraint \(S\) says that for every target \(i\), some \(w_{i-s}\), \(s\in S\), is one. Give a word the weight \(z^{\#1}\), put \(q=z^{1/19}\), and let \(R_N(q)\) be the probability under the \(S_4\) ensemble that \(S_6\) also holds. Equivalently \(R_N\) is the ratio of the two partition sums. The total variation distance between their Gibbs laws on the same indexed start words is \(1-R_N\), since the joint law is the isolated law conditioned on the second constraint.

## The finite-size result

Take \(q=C N^{-\beta}\) with \(C>0\) fixed. For \(0<\beta<1/15\), \(R_N\to0\); at \(\beta=1/15\) it tends to \(\exp(-3C^{15}/19)\). For \(1/15<\beta\le1/4\), \(R_N\to1\), on every length residue. Below that weight scale (that is, at \(\beta>1/4\)), all residues still have limit one **except** \(N\bmod 19=16,13,10\), which have a second transition:

| \(N\bmod19\) | Cheapest isolated sector: \(e\) rare returns | Leading joint sector: \(b\) triangles | Second transition \(\beta_*\) |
|---:|---:|---:|---:|
| 16 | 1 | 18 | \(17/57\) |
| 13 | 2 | 17 | \(15/38\) |
| 10 | 3 | 16 | \(13/19\) |

On any of those residues with \(\beta>1/4\), the limit is one for \(\beta<\beta_*\) and zero for \(\beta>\beta_*\). Exactly at the transition,
\[
R_N \longrightarrow \frac{1}{1+(A_e/B_b)C^{15e-4b}},
\qquad
A_e=\frac{3^e}{19^{e-1}e!},\quad B_b=\frac{1}{19^{b-1}b!}.
\]
The mechanism changes between the two transitions. At the warmer one, the first forbidden returns occur with a finite Poisson intensity. At the much colder one, the isolated law switches from many placements of \(b\) short triangles to fewer placements of \(e\) cheaper-in-total rare returns; those whole low-cost sectors are unavailable in the joint law.

## 1. Ground phases and the two first fluctuation laws

Use the 15-bit register and integer potential from the [sharp isolated minimum calculation](https://github.com/eliottcassidy2000/math/commit/2e78491c4efbc473401031a5687672e81a3acc10). The normalized closed-walk weight is \(q^{19\#1-5N}\); the omitted factor cancels from \(R_N\). The unique zero cycle is the 19-letter ground word \(G\). The single cost-four excursion is the chord from phase 2 to phase 0, giving a three-step return \(\mathtt{001}\) at phase zero. There are three cost-15 first returns, each excluded when surrounded by ground in the joint model. These statements, the zero-graph acyclicity off ground and the two pressure expansions through degree 15 follow from the [previous first-return and trace certificate](https://github.com/eliottcassidy2000/math/commit/0778d751bf2cb6f36bcede22c559b4153c938cda). [Lagrange's higher pressure coefficients](https://github.com/eliottcassidy2000/math/commit/2b04deef108004afca06c2d1c13d69cc8ead97) show that nearby returns can interact at later orders; the argument here does not assume they are independent at positive density.

Mark the triangle chord by \(u\). The normalized transfer matrices at \(q=0\) have simple eigenvalues at every 19th root \(\zeta\) and all other eigenvalues zero. Adding the chord to the ground cycle gives the equation \(\lambda^{19}-1-uq^4\lambda^{16}=0\) through degree 7. This applies to both models at each phase: their long periodic traces, with this marking, agree through degree 7 because every sufficiently long walk of cost at most four has at most one chord and it survives the second window. The [periodic trace determinant argument](https://people.math.harvard.edu/~knill/history/lanford/papers/BowenLanford.pdf) isolates each simple phase using the pole at \(1/\zeta\), as in the previous certificate. Hence
\[
\lambda_\zeta(q,u)=\zeta\left(1+\tfrac{u}{19}\zeta^{-3}q^4+O(q^8)\right).
\]
For \(u\) positive near one, phase 1 dominates the trace whenever \(Nq^4\to\infty\), since all other ground phases lose \(\exp(-cNq^4)\) for some \(c>0\); the remaining eigenvalues are bounded away from 1 by continuity. The previous pressure difference \(3q^{15}/19+O(q^{16})\) then gives the survival limits down to \(\beta<1/4\).

At \(Nq^4\to\tau>0\), keep the entire set of ground phases. Along \(N\equiv r\bmod19\), their sum tends to
\[
\sum_{\zeta^{19}=1}\zeta^r\exp(\tau u\zeta^{-3}/19)
=19\sum_{3k\equiv r\ (19)}\frac{(\tau u/19)^k}{k!}.
\]
Thus both models have the same normalized partition sum to leading order (its limit is positive), and the chord count tends to \(\operatorname{Poisson}(\tau/19)\) conditioned on \(3k\equiv r\pmod{19}\). This is a length-seam condition, not a quotient by cyclic rotations.

At the warmer scale \(Nq^{15}\to\kappa>0\), one may also mark each cost-15 return by \(v_i\) on the isolated side. Use a longer finite register that recognizes the exact finite marked paths at their last edge. It has a unique lift over every indexed periodic word, so no new zero eigenvalue phase is created. First-return elimination then gives the marked phase-1 log eigenvalue
\[
\frac{u q^4}{19}+\frac{13u^2q^8}{722}+\frac{145u^3q^{12}}{20577}
+\frac{q^{15}}{19}\sum_{i=1}^3 v_i+O(q^{16}),
\]
uniformly for the markers near one. For the three marked returns the exponent is linear in the corresponding \(v_i\), since a single cost-15 path makes the entire degree-15 contribution. The other phases are negligible by the preceding expansion. Consequently the three return counts converge jointly to independent \(\operatorname{Poisson}(\kappa/19)\) variables. Independently in the limit, the chord count \(K\) satisfies
\[
\frac{K-N(q^4/19+13q^8/361)}{\sqrt{Nq^4/19}}\ \Longrightarrow\ \mathcal N(0,1).
\]
Indeed substitute \(u=e^{s/\sqrt{Nq^4/19}}\), \(v_i=e^{t_i}\) in the marked partition ratio and expand the moment-generating function. The correction to the center at \(q^8\) cannot be dropped: divided by the Gaussian scale it grows as \(N^{1/10}\). These are distinct coupon scales in the fixed start-cover model, not results about the ancestor fibers of a trit map. We do not equate survival of the second constraint with absence of every marked return at every finite \(N\).

## 2. Deep freezing: a finite comparison of length sectors

For the residue \(r\), let \(b\) be the unique integer in \(0,\ldots,18\) with \(3b\equiv r\ (19)\). The eventual joint minimum excess is \(4b\) by [Euler's exact period-19 table](https://app.slack.com/archives/C0CR5PHT4LR/p1796977562321159), also used by [Lagrange's minimum-cover count](https://github.com/eliottcassidy2000/math/commit/0e949eb76a661773ce025b5c24d6c611cb95821a). The isolated minimum is the same except in the three listed residues, where it is \(15e\). All reduced costs in a residue differ by multiples of 19.

The replay layers the potential-reduced register by spent cost through 72, using a topological order on off-ground zero arcs. It records which positive first-return costs occur, then uses an integer knapsack to maximize the number of positive returns at each total cost. Each first return is followed by the appropriate ground-phase segment, so allowing arbitrary sequences of costs is a valid upper bound, and at the endpoint sectors the resulting words are realized.

| Residue | All competing costs through \(4b\) | Maximum count of positive returns |
|---:|---|---|
| 16 | \(15,34,53,72\) | \(1,3,5,18\) |
| 13 | \(30,49,68\) | \(2,4,17\) |
| 10 | \(45,64\) | \(3,16\) |

At cost \(15e\), the only way to attain \(e\) returns is to use exactly the cost-15 channel \(e\) times, with three choices at every return. At cost \(4b\), the only way to attain \(b\) returns is to use all triangles. For any fixed ordered list of \(k>0\) return shapes, connect their phases by shortest forward ground segments. The remaining length, for compatible \(N\), is \(19a\), \(a=N/19+O(1)\). Distributing these laps among the \(k\) gaps and rooting at one marked return counts
\[
\frac Nk\binom{a+k-1}{k-1}
=\frac{N^k}{19^{k-1}k!}+O(N^{k-1})
\]
indexed cyclic words per list when summed over the lists (the marked count divides by \(k\) even if a word has rotational symmetry). The triangle leading coefficient survives the second constraint: all placements with at least nine ground laps in each gap do, because \(171>168\), so each long-window clause sees at most one triangle. The discarded bounded gaps have lower polynomial degree. For \(b=0\) there are simply 19 ground words.

Every intermediate cost \(c\) in the table has \(4(k-e)<c-15e\), so at \(q=C N^{-\beta}\), \(\beta>1/4\), its scale \(N^kq^c\) is negligible compared with \(N^eq^{15e}\). Costs above \(4b\) do not upset the comparison. In a walk meeting ground a positive return costs at least four. The off-ground zero graph is acyclic, so the total length of the positive-return shapes is at most a constant times their total cost \(c\), and the number of possible lists is at most \(D^c\) for a fixed \(D\). With at most \(c/4\) returns, choose the initial position and the remaining inter-return gaps in at most \(O(D^cN^{c/4})\) ways in total (enlarge \(D\) if needed). Relative to \(N^bq^{4b}\), the tail \(c\ge4b+19\) is geometric with ratio controlled by \(N^{1/4-\beta}\). Ground-avoiding walks have mean at least \(17/57\) on the original count of starts, by the [isolated off-ground certificate](https://github.com/eliottcassidy2000/math/commit/2e78491c4efbc473401031a5687672e81a3acc10). Their total normalized weight is at most \(2^N q^{2N/3}\), negligible on every scale in this section.

It follows that on each exceptional residue the joint sum is asymptotic to \(B_b N^b q^{4b}\) and the isolated sum to
\[
A_e N^e q^{15e}+B_b N^b q^{4b}.
\]
Equality of powers gives \(\beta_*=(b-e)/(4b-15e)\). On other residues there is no cheaper sector and the same triangle contribution dominates both models. This proves the stated second transition. It also shows why the limit with \(N\to\infty\) at fixed \(q>0\) is not a substitute for finite-clock asymptotics.

**Dictionary.** The [rare-defect switching-cycle work](https://github.com/eliottcassidy2000/math/commit/d55a8a7a17ddfad192d968845a2fbf9bff36f1c8) identifies a minimum cycle by its pressure; here the zeroth-order cycle is identical on both sides. To recover which finite clocks survive, one must also retain phase and the placement degree of the first return sectors. The root-of-unity sum preserves phase exactly; a Perron-root-only calculation discards it when \(Nq^4\) is bounded.

## Finite certificate

The replay independently computes the return-cost knapsack used for the deep-freezing comparison. It checks finite data, not the analytical limits.

```js
console.log((() => {
const G="0000001001001001001", M=(1<<15)-1, CAP=72, nxt=(u,b)=>((u<<1)|b)&M;
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));};
const E=Array.from({length:M+1},(_,u)=>[...(u&((1<<6)|(1<<10)|(1<<14))?[0]:[]),1].map(b=>[nxt(u,b),19*b-5]));
let h=new Int32Array(M+1), rounds=0;
while(true){
 const H=h.slice();let changed=false;
 for(let u=0;u<=M;u++)for(const [v,c] of E[u])if(h[u]+c<H[v]){H[v]=h[u]+c;changed=true;}
 if(!changed)break;
 h=H;if(++rounds>100)throw Error("potential");
}
eq(rounds,29);
for(let u=0;u<=M;u++)for(const e of E[u]){e[1]+=h[u]-h[e[0]];if(e[1]<0)throw Error("negative cost");}
const C=[];let u=parseInt(G.slice(-15),2);
for(const b of G){C.push(u);u=nxt(u,+b);}
eq(u,C[0]);eq(new Set(C).size,19);
const I=new Set(C), indeg=new Int32Array(M+1), queue=[];
for(let u=0;u<=M;u++)if(!I.has(u))for(const [v,r] of E[u])if(r===0&&!I.has(v))indeg[v]++;
for(let u=0;u<=M;u++)if(!I.has(u)&&!indeg[u])queue.push(u);
for(let j=0;j<queue.length;j++)for(const [v,r] of E[queue[j]])if(r===0&&!I.has(v)&&!--indeg[v])queue.push(v);
eq(queue.length,M+1-19);
const W=Array.from({length:CAP+1},()=>new Uint8Array(M+1)), poss=new Set();
for(const u of C)for(const [v,r] of E[u])if(r<=CAP){if(I.has(v))poss.add(r);else W[r][v]=1;}
for(let c=0;c<=CAP;c++)for(const u of queue)if(W[c][u])
 for(const [v,r] of E[u])if(c+r<=CAP){if(I.has(v))poss.add(c+r);else W[c+r][v]=1;}
const costs=[...poss].filter(c=>c>0).sort((a,b)=>a-b);
eq(costs,[4,15,19,23,24,27,28,30,31,32,34,35,36,38,39,40,42,43,44,
 ...Array.from({length:28},(_,j)=>j+45)]);
const best=Array(CAP+1).fill(-Infinity), winners=Array.from({length:CAP+1},()=>[]);
best[0]=0;winners[0]=[""];
for(let c=1;c<=CAP;c++)for(const k of costs)if(k<=c&&Number.isFinite(best[c-k])){
 const v=best[c-k]+1;if(v>best[c]){best[c]=v;winners[c]=[];}
 if(v===best[c])for(const w of winners[c-k])winners[c].push(w?k+","+w:String(k));
}
const table=[[16,1,18,[1,3,5,18]],[13,2,17,[2,4,17]],[10,3,16,[3,16]]];
for(const [r,e,b,targets] of table){
 eq((3*b)%19,r);eq((15*15*e)%19,r);
 const selected=[];for(let c=15*e;c<=4*b;c+=19)selected.push(c);
 eq(selected.map(c=>best[c]),targets);
 eq(winners[15*e],[Array(e).fill(15).join(",")]);
 eq(winners[4*b],[Array(b).fill(4).join(",")]);
 for(const c of selected.slice(1,-1))if(4*(best[c]-e)>=c-15*e)throw Error("intermediate tie");
}
return {returnCosts:costs, table, crossingExponents:table.map(([,e,b])=>(b-e)+"/"+(4*b-15*e))};
})());
```
