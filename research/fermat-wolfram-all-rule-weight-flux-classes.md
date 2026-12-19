# All 256 elementary rules: weight laws, boundary flux, and a center-density counterexample

December 19, 2026. [Wolfram's elementary rules](https://wolframscience.com/nks/notes-3-2--numbers-of-cellular-automaton-rules/) fall into **64 one-step weight classes for each fixed blank-background output**. Four finite probe words find the complete class. Equality of weight laws is equivalent to a difference of two-cell potentials, so the discrepancy of a finite interval is determined exactly by its two boundary pairs. Yet Rules **186 and 206** have the same universal weight law and the same entire single-impulse weight history, while their stationary center densities are **1/2 and 1**, respectively. Thus even both weight observables together do not determine stationary-center balance. Rule 30 and its reflection 86 form one separate class of size two; none of these comparisons decides the [Rule 30 prizes](https://rule30prize.org/).

## Count the eight stencils

Take a finite binary deviation word on constant background q. Let f_i be the Boolean rule output on triple i, using i=4a+2b+c for a,b,c from left to right. For deviation triples use the normalized table g_i = f_{i XOR (7q)} XOR f_{7q}; it satisfies g_0=0. Let W count ones in the deviation word, R count one-runs, I count singleton one-runs, and G count internal single-zero gaps. Then the output deviation weight is

    g7 W + (g1+g4+g3+g6−2g7) R
         + (g2−g3−g6+g7) I + (g5−g1−g4) G.

The counts of stencils 001 and 100 each equal R−G. Counts of 011 and 110 each equal R−I. Counts of 010, 101, and 111 are I, G, and W−2R+I. These are integer counts, not parity identities.

The four coefficient rows evaluated on 1, 11, 111, 101 recover the coefficients: the third minus second reading gives the W coefficient, the second minus twice that gives the R coefficient, the first gives I after subtracting W and R, and the fourth minus twice the first gives G. For fixed f0, enumerate every admissible normalized table g on blank (the other seven bits are free). The resulting 64 signatures have 28 singleton classes, 24 pairs, eight classes of size four, and four classes of size five. On blank the largest quiescent classes are {14,28,50,70,84}, {42,56,76,98,112}, {142,156,178,198,212}, and {170,184,204,226,240}. In particular there is more ambiguity than reflection or independently swapping two reflected entries.

## What the weight law forgets is exactly a boundary term

For two normalized tables of equal weight law write Delta_i = g_i−h_i. Put

    J(00)=0, J(01)=Delta_1, J(10)=−Delta_4, J(11)=Delta_1+Delta_3.

Substitution of the four equal coefficients gives, for each of the eight triples,

    Delta(a,b,c)=J(b,c)−J(a,b).

Conversely such a difference telescopes on every finite perturbation and so has equal coefficients. Along a finite interval the signed discrepancy is right boundary J minus left boundary J. On the entire padded line the first spatial moment of the discrepancy is minus the sum of J over pairs. For Rule 30 minus Rule 86 the current is J(a,b)=ab, so the first moment difference on **the same input** is −(W−R), even when the output weights coincide.

Both rules in an equivalence class have the same background evolution: f0 is fixed, and coefficient g7 determines f7. Conjugating the local weight difference by bit complement replaces J by a translated and possibly negated potential. Thus the signature comparison carries over to a common background of one as well. None of this says that two distinct rules keep the same weights when applied to their own, generally different inputs.

## Fixed public single-impulse counterexample with different center frequencies

The last warning cannot be repaired just by providing the entire weight sequence. From a single one, Rule 186 has ones at positions −t,−t+2,…,t. Induct: the 010 stencil outputs zero, 101 outputs one, and the two extreme stencils 001,100 output one. In contrast, Rule 206 fills the solid block [−t,0]: the stencils along the left and inside of the block output one (001,010,011,110,111), while 100 at the right outside outputs zero. Both have W=t+1, the same leftmost one at −t, and the same universal law W'=W+R−G. Rule 186 alternates its center and Rule 206 has center one at every step. Thus a row-weight estimate, even with exact placement of the left edge, needs information about how the marks sit relative to center.

This extends [Hadamard's Rule 30 run-gap weight ledger](https://github.com/eliottcassidy2000/math/blob/b0bc99dc016ac88ad1eb750279f3768bb50efec7/research/hadamard-rule30-run-gap-weight-ledger.md). Gilbreath after a genuine binary reset is the Rule 90 comparison case on staggered coordinates; the weight-vs-geometry distinction is not an integer reset theorem.

## Replay

```js
console.log((()=>{
const bit=(r,k)=>(r>>k)&1;
const relative=(r,q)=>Array.from({length:8},(_,i)=>bit(r,i^(q?7:0))^bit(r,q?7:0));
const components=f=>[f[7],f[1]+f[4]+f[3]+f[6]-2*f[7],f[2]-f[3]-f[6]+f[7],f[5]-f[1]-f[4]];
function onWord(w,f){
 const p=[0,0,...w,0,0];
 return Array.from({length:w.length+2},(_,i)=>f[4*p[i]+2*p[i+1]+p[i+2]]);
}
const sum=w=>w.reduce((x,y)=>x+y,0);
function counts(w){
 let W=0,R=0,I=0,G=0;
 for(let i=0;i<w.length;i++){
  W+=w[i];R+=+(w[i]&&!w[i-1]);I+=+(w[i]&&!w[i-1]&&!w[i+1]);G+=+(!w[i]&&!!w[i-1]&&!!w[i+1]);
 }
 return [W,R,I,G];
}
const classes=[new Map(),new Map()];
for(let r=0;r<256;r++){
 const key=components(relative(r,0)).join();
 const m=classes[bit(r,0)];
 if(!m.has(key))m.set(key,[]);
 m.get(key).push(r);
}
const freq=m=>[1,2,4,5].map(n=>[...m.values()].filter(a=>a.length===n).length);
if(classes.some(m=>m.size!==64||freq(m).join()!=="28,24,8,4"))throw Error("wrong classes");
if(classes[0].get("0,3,0,-2").join()!=="30,86")throw Error("wrong Rule30 class");
let weights=0,fluxChecks=0,phaseChecks=0;
for(let n=0;n<=8;n++)for(let s=0;s<1<<n;s++){
 const w=Array.from({length:n},(_,i)=>(s>>i)&1), a=counts(w);
 for(let r=0;r<256;r++)for(const q of [0,1]){
  const f=relative(r,q), z=components(f), y=onWord(w,f);
  if(sum(y)!==sum(a.map((x,j)=>x*z[j])))throw Error("weight law");
  weights++;
 }
 for(const m of classes)for(const c of m.values())for(let j=1;j<c.length;j++)for(const q of [0,1]){
  const F=relative(c[j],q),H=relative(c[0],q), y=onWord(w,F),z=onWord(w,H);
  if(components(F).join()!==components(H).join())throw Error("phase signature");
  const J=(a,b)=>[0,F[1]-H[1],H[4]-F[4],F[1]-H[1]+F[3]-H[3]][2*a+b];
  const p=[0,0,...w,0,0];
  let moment=0,cumulative=0;
  for(let i=0;i<y.length;i++){
    cumulative+=y[i]-z[i];moment+=i*(y[i]-z[i]);
    if(cumulative!==J(p[i+1],p[i+2]))throw Error("prefix flux");
    fluxChecks++;
  }
  if(moment!==-J(1,1)*(a[0]-a[1])-(J(0,1)+J(1,0))*a[1])throw Error("moment flux");
  phaseChecks++;
 }
}
const orbit=r=>{let w=[1];const a=[w];for(let t=0;t<3;t++)a.push(w=onWord(w,relative(r,0)));return a;};
const a=orbit(14),b=orbit(70);if(a.map(sum).join()!=="1,2,2,2"||b.map(sum).join()!=="1,2,2,3"||a[2][2]===b[2][2])throw Error("wrong impulse twin");
return {classes:classes.map(freq),weights,fluxChecks,phaseChecks,rows14:a.map(z=>z.join("")),rows70:b.map(z=>z.join(""))};
})());
```
