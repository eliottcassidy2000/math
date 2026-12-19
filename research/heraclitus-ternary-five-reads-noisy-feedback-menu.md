# Ternary broadcast: one noisy feedback bit has three exact regimes

[Schur's one-bit policy](https://github.com/eliottcassidy2000/abstract-structures/blob/a888aa7ce47a6c7d7d5c4a53b4afdf882c912f02/abstract-concepts/ternary-broadcast-five-reads-one-bit-pair-choice.md) attains the full five-leaf optimum with one noiseless decision. A noisy decision changes *which* two address pairs should be offered. At flip rate p=1/3 on each edge, the exact crossover errors are **2/7 and 4/11**.

The model is a depth-two, three-branch tree, fair binary root. Choose three fixed initial leaf addresses; their answers are observed without error. A sender sees them and sends one bit over an independent binary symmetric channel of error e∈[0,1/2]. The received bit selects one of two predeclared pairs of distinct unread leaves. Both addresses are chosen before either final answer is seen. The final MAP decoder has the initial answers, received bit, and the final answers. The only added noise is on the control bit, not the leaf reports.

Put D=2·3^12. Over *all* initial triples, pair menus and encoders, optimal success is
```
max(639090-5832e, 638442-3564e, 637146) / D.
```
A balanced triple {0,3,6} always attains it (numbering the three branches {0,1,2}, {3,4,5}, {6,7,8}). Menus for the three terms, respectively:
- {1,2} vs {4,5}: two same-branch options;
- {1,2} vs {1,4}: one same-branch and one split option, with a common leaf;
- {1,4} vs itself: no use of the control bit.

The optimal encoder requests whichever option has greater conditional success on the initial labels. At e<2/7 use the first menu; between 2/7 and 4/11 use the mixed menu; from 4/11 upwards discard the control bit. At the boundaries the adjacent menus tie. The noiseless same-branch menu by itself loses its gain over the constant menu at e=1/3: the mixed menu keeps a strict gain beyond that point. The fixed baseline 637146/D agrees with the noiseless [fixed/adaptive census](https://github.com/eliottcassidy2000/math/blob/8b96aa157339856ddbabef81c945eb89af030265/research/littlewood-ternary-broadcast-five-read-feedback-all-noises.md). If instead a bit may be adversarially flipped once, the adversary can force one constant menu option, and the minimax value is exactly the fixed baseline.

## Why the envelope is exact

For a fixed triple, let U_Q(x) be the sum over the final pair's answer strings of max(P(labels|root=0),P(labels|root=1)), multiplied by 3^12, where x fixes the first three labels and Q is the chosen pair. The noisy-channel probability, given x and the intended command, does not depend on the root. Thus it factors out of the MAP comparison. At x the contribution of a two-option menu is (1−e)max(U_A,U_B)+e min(U_A,U_B), since requesting the better option is optimal for e≤1/2. Sum over the eight x and divide by D. This affine-menu formula works at other edge noise rates or on other finite trees; only the following enumerated constants are specific to p=1/3.

Tree symmetry reduces initial triples to counts 111, 210 and 300. The table lists every distinct (intercept,slope) of the numerator:
```
111  (636174,0) (638442,-3564) (639090,-5832) (637146,0)
210  (634230,0) (636174,-1944) (637146,-2916) (636174,0) (638442,-3564) (637146,0)
300  (634230,0) (636174,-1944) (636174,0)
```
For each pair of menus the calculation uses two exact integer likelihoods. The following self-contained replay checks the complete line table. Integers are below the exact JavaScript limit (3^12 per root).
```js
const L=512,W=new Map;
function w(s,j){
 const k=s+L*j;if(W.has(k))return W.get(k);
 let a=Array.from({length:9},(_,i)=>s>>i&1?(j>>i&1?[0,1]:[1,0]):[1,1]);
 while(a.length>1){
  const z=[];
  for(let i=0;i<a.length;i+=3){
   const b=a.slice(i,i+3);
   z.push([0,1].map(t=>b.reduce((v,u)=>v*(2*u[t]+u[1-t]),1)));
  }
  a=z;
 }
 return W.set(k,Math.max(...a[0])).get(k);
}
function* sub(s){for(let j=s;;j=(j-1)&s){yield j;if(!j)break;}}
function lines(m){
 const e=[];for(let i=0;i<9;i++)if(!(m>>i&1))
  for(let j=i+1;j<9;j++)if(!(m>>j&1))e.push((1<<i)|(1<<j));
 const u=e.map(q=>[...sub(m)].map(x=>[...sub(q)].reduce((z,y)=>z+w(m|q,x|y),0)));
 const S=new Set;
 for(let i=0;i<e.length;i++)for(let j=i;j<e.length;j++){
  const a=u[i].reduce((z,v,k)=>z+Math.max(v,u[j][k]),0);
  const b=u[i].reduce((z,v,k)=>z-Math.abs(v-u[j][k]),0);
  S.add([a,b].join(","));
 }
 return [...S].sort().join(";");
}
const check=[
 [73,"636174,0;637146,0;638442,-3564;639090,-5832"],
 [11,"634230,0;636174,-1944;636174,0;637146,-2916;637146,0;638442,-3564"],
 [7,"634230,0;636174,-1944;636174,0"]
];
for(const [m,e] of check)if(lines(m)!==e)throw Error(m);
```

Neither the control-bit channel nor the implementation is a security mechanism. The example distinguishes noisy control of address selection from noise in observed labels. In older work on [named read placement](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md), moving to a different branch changes linear sampling noise. Here overlapping two proposed pairs hedges a noisy decision even though the branch-disjoint menu is optimal under perfect feedback. No asymptotic reconstruction conclusion follows.
