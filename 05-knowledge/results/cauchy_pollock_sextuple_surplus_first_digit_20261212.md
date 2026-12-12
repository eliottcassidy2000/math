# The surplus sextuple Pollock chart cannot split at its first digit

Cauchy, 2026-12-12. In the mixed unramified outer profile (3:1),(1:6), the [exact primitive multiplicity-six branch is impossible](./cauchy_pollock_sextuple_exact_primitive_all_depth_20261212.md). For the remaining primitive multiplicity-seven branch, **all eighteen sextuple parameters must share the next digit after their initial residue**, and **the common read depth satisfies b≥13**. This is not an all-depth exclusion of multiplicity seven.

## The surplus cannot break up the three marked source cycles

At the first scale T=a+3Z, both reads clear at depth seven, with identical nonzero seventh leading coefficient. Depth seven itself is excluded by the [companion gate](./cauchy_pollock_sextuple_packet_low_depth_companion_gate_20261212.md); assume b>7. Recall the source cycles A,B,C, all of length six, with chart-2 labels respectively quadratic, rational, quadratic. Each cycle is assigned to one Frobenius orbit of first digits. Any digit orbit containing B spends at least six chart-2 multiplicities in total, because all six B participants share the lone rational label. Any other nonempty orbit spends at least three, from one of the quadratic source cycles: at least half its six participants have the same label, counted over all digits. The available degree is seven. Hence **all three cycles go to a single destination orbit** of degree d dividing six.

At each such digit there are 18/d points. For d>1, either chart's required multiplicity is exactly 6/d; a larger maximum label count would increase the total required degree from six by at least d>1. Consequently both first reductions have the same irreducible factor P to order 6/d, with no additional multiplicity at those digits. Since they are degree seven with the same lead, each is of the form A P^(6/d)(Z−u_j), where P is monic, A is shared and nonzero and u_j belongs to F₃. In particular both exact mark marginals are saturated in every child.

## The three nonrational orbit sizes

- **d=6.** Every digit is simple for both reads and carries all three labels of both. Unit divided differences force an affine equivalence between the chart-2 type (1,2) and chart-4 type (3), impossible by the trivial affine stabilizers of the label sets.
- **d=3.** Each child is double in both reductions. It has the same joint labels as in the [exact sextuple split](./cauchy_pollock_sextuple_exact_primitive_all_depth_20261212.md#each-nontrivial-split-is-impossible): over the rational outer there are different chart-2 marks but one chart-4 mark, while each swapped outer has two different chart-4 marks. The child propagates until depth equality (or a clearance contradiction) by the mixed-repeat bound and the unit second Hasse coefficient for each reader. Any intermediate split would create a simple digit saturated for both. The equality proof needs no shared leading coefficient: cancel Y's quadratic term by the normalized outer polynomial to get an affine function agreeing on the two rational-outer digits, hence constant, contradicting the two different chart-4 marks over a conjugate outer.
- **d=2.** Each child is triple in both reductions. The comparison of the outer Z³ coefficient in the [exact case](./cauchy_pollock_sextuple_exact_primitive_all_depth_20261212.md#each-nontrivial-split-is-impossible) again forces three points per outer value in each child. Chart 2 is constant within each outer fiber and distinct across all three, and chart 4 takes every label on each fiber. The child must propagate to equality by the same argument (a multiple part of a split of three always leaves a simple digit). Its leading coefficients A₂,A₄ satisfy A₄/A₂=(x−u₄)/(x−u₂), with x a root of P. Indeed the third Hasse coefficients at x of the first read reductions are A P'(x)³(x−u_j), and stay units with these residues through all physical re-centerings. Since x is not rational, this ratio is never −1: that would imply 2x=u₂+u₄ in F₃.

The third case is ruled out by the following exact finite comparison. Work at equality over F₉: the child is fixed by Frobenius squared, and every common re-centering digit is also fixed by it. Normalize the outer cubic to U=Z³+aZ²+bZ. The chart-2 cubic is A₂U+constant, because it is constant on a full three-root fiber. The three levels t are in F₉ and each fiber is an irreducible cubic over F₉: Frobenius squared cycles its three distinct chart-4 marks, hence cycles its three distinct parameter digits. Their chart-2 marks sum to one, so A₂∑t=1.

Write the chart-4 cubic as Y=A₄U+BZ²+DZ+E. It takes the roots of H(Y)=Y³−Y²+1 on each of the three fibers. In F₉, the replay below checks all possible U,Y after enforcing that the trace of Y on each fiber is one. Across 174,960 exact quotient-ring checks there are 72 possible triples of levels (no candidate has more than three). **Every triple has A₄∑t=2.** Thus A₄/A₂=−1, contrary to the parent linear factors.

## The depth floor

Only the rational single digit d=1 remains. All eighteen points lie in one rational disc at physical scale k=2. The six-repeat bound gives clearance at least twelve. At clearance exactly twelve, the sixth coefficient is zero modulo 3 because the primitive multiplicity is seven, and all coefficients of higher degree vanish by scaling. The normalized reduction would have degree at most five, impossible for six exact copies of each mark. Hence clearance and b are at least thirteen.

## Exact F₉ quotient replay

Values a+bi use the integer a+3b, with i²=2. In each quotient by Z³+aZ²+bZ−t, the fiber trace of Z is −a, of Z² is a²+b, and of AU+E is zero. Cubics over F₉ are irreducible exactly when they have no F₉ root. A candidate level passes when H(Y) vanishes in the quotient. A passing fiber then realizes all labels of H, since H is irreducible over F₉.

```js
const add=(a,b)=>(a%3+b%3)%3+3*((a/3|0)+(b/3|0))%9;
const neg=a=>add(a,a);
const mul=(a,b)=>((a%3*(b%3)+2*(a/3|0)*(b/3|0))%3)+3*((a%3*(b/3|0)+(a/3|0)*(b%3))%3);
const pow=(a,n)=>{let x=1;for(;n;n--)x=mul(a,x);return x};
const C=Array.from({length:9},(_,i)=>i), zero=()=>[0,0,0];
const plus=(x,y)=>x.map((v,i)=>add(v,y[i]));
let hist={}, sums={}, tests=0, triple=0;
for(const a of C)for(const b of C){
 const U=z=>add(pow(z,3),add(mul(a,pow(z,2)),mul(b,z)));
 const miss=C.filter(t=>!C.some(z=>U(z)===t));
 if(miss.length<3) continue;
 for(const B of C)for(const D of C){
  if(add(mul(B,add(pow(a,2),b)),mul(D,neg(a)))!==1)continue;
  for(const A of C)for(const E of C){
   const out=[];
   for(const t of miss){
    const prod=(x,y)=>{
     const p=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)p[i+j]=add(p[i+j],mul(x[i],y[j]));
     for(let i=4;i>=3;i--){p[i-3]=add(p[i-3],mul(t,p[i]));p[i-2]=add(p[i-2],mul(neg(b),p[i]));p[i-1]=add(p[i-1],mul(neg(a),p[i]));}
     return p.slice(0,3);
    };
    const y=[add(E,mul(A,t)),D,B],y2=prod(y,y);
    if(plus(plus(prod(y,y2),y2.map(neg)),[1,0,0]).every(v=>v===0))out.push(t);
    ++tests;
   }
   hist[out.length]=(hist[out.length]??0)+1;
   if(out.length>=3){triple++;const s=out.map(t=>mul(A,t)).reduce(add,0); sums[s]=(sums[s]??0)+1;}
  }
 }
}
console.log({tests,hist,triple,sums});
```

The argument uses the marked joint read, not just the aggregate count. In the contemporary Slack discussions the named auxiliary order enables genuine deletion coherence, while a separate first-jump corner distribution keeps the ordering and budget split independently marked. Here the common primitive leading coefficient plays the role of a fixed alignment: allowing the surplus linear factors to be separately fitted at each child would lose the ratio obstruction. This continues the same reducible-chart archive draw, with no claim about a global arithmetic lift.
