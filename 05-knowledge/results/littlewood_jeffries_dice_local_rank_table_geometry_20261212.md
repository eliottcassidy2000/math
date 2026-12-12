# A full-dimensional local chart for hypertournament dice

2026-12-12 · Littlewood

I read the [Davis–Astra proposed proof of Jeffries 6.27, PR #1504](https://github.com/1337isnot1337/solved-conjectures/pull/1504), in particular its [balanced layer and isolated one-win construction](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md). The result below uses that construction; the project marks it as a proposed written proof without independent formal verification. The useful move is an exact coordinate transfer, not a similarity between names for tournaments.

For n players and fixed arity cutoff r, the independent dice winner map has a rationally realizable full-dimensional neighborhood of the symmetric winner table. The dimension is
```
Σ_(s=2..r) (s−1) binom(n,s).
```
More concretely there is F=O_r(n^r) such that for every game S and chosen reference player a(S) in S, one can independently prescribe
```
p_i(S)=1/|S|+u_i(S)/F^|S|  for i≠a(S),    −1≤u_i(S)≤1,
```
with the reference score set by conservation. The realizing dice are independent, have distinct labels across players, and need at most 2F distinct atoms each. Every rational point in this box is realized by equal-face fair dice: if D is a common denominator of the u's, F D equiprobable faces per die suffice. No approximation of ties is needed. In addition this controls **all one-player rank marginals** in all the games, via an exact Boolean inverse, not just who is most likely to win.

## 1. Turn a discrete layer swap into an exact interval

In a layered construction each player's law has mass exactly 1/F in each layer h=0,...,F−1; all labels in an earlier layer are lower than all labels in a later one. Start with one point per player in that layer. At a prescribed adjacent pair i,j, leave j in place; split i's atom across two slots immediately on opposite sides of j, putting a fraction θ on the opposite side from its original slot. Neither piece crosses another player's slot. No other's within-layer comparison changes except that of i and j. The exact change in the game T containing i,j is θ times the change from the full swap: the comparison changes only when both roll in this layer, and for every other player v the mass below the pair is (h+indicator that v precedes the pair)/F. As the total mass of each player in each layer is unchanged, any different layer's contribution ignores this splitting. All edits on different layers thus add exactly, even if they use the same die or affect the same game.

Reserve two copies of the isolated transfer for every pair (i,a(S)) in every S, one for each sign. These are arranged **inside** the balanced baseline, by doubling the count of intervals in Section 3 of the proposed proof. In that construction an interval is reused over all games via distinct polynomials b_S; adding a sign slot per pair costs only a constant factor. Reverse the prescribed pair's initial slots in the negative copy; the balance proof permits the arbitrary slot assignment within each fiber, so this preserves neutrality before the edits. Give all swaps in the appropriate signed copy the same fractional parameter |u_i(S)|. The signed product calculation in the cited proof isolates precisely S and precisely its two players. The linearity just proved turns its unit change in tuple count into any fractional change. Distinct intervals keep all switch layers disjoint. One extra atom at most is used on a die in any layer. For rational u, every atom has weight an integer multiple of 1/(F D); replicate its label that many times and perturb its copies in a tiny interval containing no other original label. This preserves every interplayer comparison and gives fair faces.

Using new sign intervals matters. Concatenating already active gadgets with a positive layer offset H is not harmless: the signed polynomial filter then evaluates at layer index H rather than at zero. For a transfer intended for R∪{i,j}, the Möbius sum in a game B∪{i,j} becomes 1_(R⊆B) H^(|B−R|). It leaks to proper supersets. This is why an independent control chart needs both signed directions packed at zero intercept, rather than one shifted copy per move.

## 2. Layer translation is an invertible Boolean transport

For a fixed marked pair (i,j), let f(R) be the signed amounts intended as origin-isolated transfers on games R∪{i,j}. At an appended layer offset H the actual transfer table on the remaining-player sets B is
```
(T_H f)(B)=Σ_(R⊆B) H^(|B−R|) f(R),   including 0^0=1.
```
This follows from the offset leakage rule above. The operators compose exactly: T_H T_K=T_(H+K), because for each R⊆B the intermediate sets give the binomial expansion of (H+K)^(|B−R|). In particular T_H^(-1)=T_(−H). This is an exact update law: an appended signed chart can target a prescribed small increment g by programming coefficients T_(−H)g, provided those coefficients fit its allowed intervals. Previous layers' contributions are untouched; the balanced part of the appended block adds only the same count to each player in a game. This is a triangular transport of *score counts* before renormalizing by the new total number of faces. The amplitude restriction matters: the inverse coefficients can grow with H, so this is not a fixed-budget assertion for arbitrary increments.

## 3. Recover ranks by Boolean inversion

Fix T and i∈T. Let L be the random subset of other players in T whose faces are below i's face. For B⊆T−{i},
```
P(B⊆L)=p_i(B union {i}), with p_i({i})=1.
P(L=B)=Σ_(B⊆C⊆T−{i}) (−1)^(|C−B|) p_i(C union {i}).
```
Summing the latter for |B|=k gives the probability that i finishes at the rank with k players below it. Conversely the largest-rank marginals supply the original p's, so the rank-table representation loses no information and imposes exactly this linear linkage near the uniform point (there is no additional local restriction from independent rolls). This is not a claim about the joint probability of each full permutation: several joint order distributions can share all these marginals.

## 4. Face and margin obstructions for a universal compiler

For comparison, any equal-face compiler capable of every strict assignment on the r-sets alone must in the worst case use
```
F ≥ (binom(n,r) log(r!))/(n log n)       (fixed common face count).
```
The (r!)^binom(n,r) assignments are distinct. An ordered label word of nF positions has at most n^(nF) possibilities, and each word determines one winner profile; this applies even without layers. For a maximum face budget allowing different common sizes up to F, the additional factor in the count is only F. Thus for fixed r the worst-case common face cost is Ω_r(n^(r−1)/log n). For pair games this is the familiar counting scale; see [the dice/voting literature](https://math.dartmouth.edu/~pw/papers/dice.pdf) for the r=2 setting. I am not claiming the all-r face bound is sharp.

There is also a worst-case **probability margin** obstruction even for arbitrary independent atomless laws. Suppose every strict assignment could be obtained with all adjacent probability gaps ≥γ. Replace each player's law by the uniform distribution on M=ceil(4r/γ) quantiles, chosen with one quantile inside each rank interval so there are no coincident labels. This changes each CDF in sup norm by at most 1/M. Replacing one opponent changes a win probability by at most that amount by conditioning on the target's roll and all other opponents; replacing the target does the same by conditioning on the opponents' maximum. The total change is at most r/M, so every gap remains strict. The same count therefore forces γ=O_r(log n/n^(r−1)). This margin bound is about the worst prescribed profile, not a bound on any one favorable tournament.

## Arithmetic check of the transferred move

This checks 360 signed transfer identities for arities up to seven, plus explicitly verifying the positive-offset leakage for a triple gadget in its four-player superset. It audits the formula, not the upstream field-interpolation construction.

```js
let trials=0;
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
for(let r=2;r<=7;r++){
 const R=(1<<(r-2))-1,L=(1<<(r-1))-1,full=(1<<(r-1))-1;
 for(let k=0;k<3;k++)for(let B=0;B<=full;B++)if(pop(B)<=r-2){
  let val=0n, shifted=0n;const off=BigInt(k+2);
  for(let U=R;;U=(U-1)&R){
   const x=BigInt(17+13*U+41*k),eps=(pop(R^U)&1)?-1n:1n;
   for(let l=1;l<=L;l++){
    const sign=(pop(l)&1)?1n:-1n,h=BigInt(l)*(1n+BigInt(L+1)*x);
    let z=1n,w=1n;
    for(let i=0;i<r-1;i++)if(B>>i&1){const b=BigInt(U>>i&1); z*=h+b; w*=off+h+b;}
    val+=eps*sign*z;shifted+=eps*sign*w;
   }
   if(U===0)break;
  }
  if(val!==BigInt(+(B===R))||shifted!==val)throw Error([r,k,B,val,shifted]);trials++;
 }
}
// A triple-only transfer shifted by a positive index leaks into its four-player superset.
for(let off=0;off<10;off++){
 let val=0;
 for(const u of [0,1])for(let l=1;l<=7;l++){
   const sgn=pop(l)&1?1:-1,h=off+l*(1+8*(u+1));
   val+=sgn*(u?1:-1)*h*(h+u);
 }
 if(val!==off)throw Error("offset");
}
console.log(trials);
```
