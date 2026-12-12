# Optimal frozen seams cannot mix the two arms of one cheapest pair

December 12, 2026. With all six populations positive, suppose there is a **unique cheapest singleton pair** in the [all-population six-type seam formula](https://github.com/eliottcassidy2000/math/commit/d0cea2fb95804caf4f2770bde58ea42a126319d8). Then every optimal physical palette has exactly one of the minimizing clone contact signatures, uniformly across the entire board. This includes the tie where the two ways to charge that pair are equally cheap: different layers of its corresponding doubled type cannot choose different arms. This classifies excess counts on contacts, not the full physical edge colorings.

Use populations (a,b,c,d,e,f) in order ABC, ACB, BAC, BCA, CAB, CBA. Write e(i,j) for the red cross-contact count between two physical layers minus 2. The optimal excess above the baseline is
```text
L = min(bc+a min(b,c), cf+d min(c,f), bf+e min(b,f)).
```
By permuting the three singleton words with their corresponding doubles it suffices to treat the unique cheapest pair (b,c). Then e is exactly 1 on all B–C layer pairs, and on either all A–B pairs or all A–C pairs, according to the chosen arm. It is zero on all other pairs, including same-type pairs. The allowable arm charges the smaller of b,c, with either coherent choice allowed if b=c.

## Sampling equality forces its support

The all-population proof gives two inputs: optimal physical boards have no negative e, and for every nonnegative one-per-type sample with vector q=(q_ij), the inequality
```text
S_q(x) = sum q_ij x_i x_j ≥ L(x)
```
holds at *all positive real* weights x, not just at the actual populations n. The average S_q(n) is the physical cross-type excess. With nonnegative same-type excess and physical optimum L(n), every sample attains equality at n and every same-type pair has e=0.

If a single one of the six signatures minimizes at n, it remains the unique polynomial L_* in an open box around n. The nonnegative multi-affine difference S_q−L_* vanishes at the center, where its value is the average of its values at the corners. Thus it vanishes at each corner, hence identically on the box; the coefficients q are exactly the winning signature. Since every physical cross-type pair occurs in some sample, the result holds contact by contact.

If b=c, but their pair is strictly cheaper than the other pairs, slightly varying d,e,f keeps L unchanged. Nonnegativity and equality at n force the derivatives of S_q in those three directions to be zero. Each derivative is a sum of nonnegative q_ij times positive weights, so every pair incident to d,e,f has zero excess. Varying a while keeping b=c gives q_AB+q_AC=1. Equality of the total then gives q_BC=1. For a fixed physical A layer, choosing arbitrary B,C in these sample equalities forces its A–B excess to be independent of which B was picked, and the same for C. So any prospective heterogeneity is confined to **which arm each A layer chooses**.

## The five-layer constraint removes mixed arms

Suppose A and A' chose opposite arms. Restrict to those two layers, any B and C layers, and one F layer (type CBA, the third singleton). The ten contact pairs must have excess 1 precisely on A–B, B–C, C–A', and 0 elsewhere. This pattern is impossible. The replay below obtains the exact two-layer domains of the six binary cross edges, including the frozen diagonal triangles; then the triangles across three distinct layers force a contradiction by deletion of 24 masks. No branching, phase quotient or restrictions on private edges are used. Even though the four-layer restriction without F is feasible, the third singleton forbids mixing. The two coherent arms individually attain the optimum by the six existing schedules. This leaves ties between distinct cheapest singleton pairs outside the classification.

## Near-optimum control in an open chamber

If only one of the six polynomials is minimal, choose ε>0 so the closed ε-box about n remains positive and stays in that chamber. For a sample's gap G=S_q−L_*, hold four coordinates at n and perturb the pair i,j by all four sign choices of ε. These four values are nonnegative, with average G(n); their signed average is ε²(q_ij−q^*_ij). Thus
```text
G(n) ≥ ε² |q_ij−q^*_ij|.
```
On a nonnegative physical palette with excess Δ above the optimum, at most a fraction Δ/ε² of named one-per-type samples can have any wrong contact coefficient, because the average sample gap is at most Δ and a nonzero integer coefficient difference has absolute value at least one. The same estimate implies for each pair of types separately that at most that fraction of physical contacts have the wrong excess. For palettes with negative pairs, the separate [deletion charge](https://github.com/eliottcassidy2000/math/commit/d0cea2fb95804caf4f2770bde58ea42a126319d8) gives Δ≥m−3−median(b,c,f), where m is the population of the original board. The result is a stability statement about the marked frozen seam, not unrestricted Erdős #151.

## Five-layer replay

```js
(()=>{
const D=[5,1,4,5,2], pairs=[], id={};
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){id[i+","+j]=pairs.length;pairs.push([i,j]);}
const extra=new Set(["0,1","1,2","2,3"]);
const slot=(i,j,e)=>i===j?[-1,D[i]>>e&1]:[id[Math.min(i,j)+","+Math.max(i,j)],2*e+ +(i>j)];
const fixed=Array.from(pairs,()=>[]), T=[];
for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let k=0;k<5;k++){
 const z=[slot(i,j,0),slot(i,k,1),slot(j,k,2)], ids=[...new Set(z.filter(([p])=>p>=0).map(([p])=>p))];
 if(ids.length===1)fixed[ids[0]].push(z);
 if(ids.length===3)T.push(z);
}
const pc=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const A=pairs.map(([i,j],p)=>Array.from({length:64},(_,i)=>i).filter(m=>pc(m)===2+extra.has(i+","+j)&&fixed[p].every(t=>new Set(t.map(([q,k])=>q<0?k:m>>k&1)).size===2)));
const initial=A.map(a=>a.length);
if(A.some(a=>!a.length))throw Error("bad initial pair domain");
let again=true, removed=0;
while(again){
 again=false;
 for(const t of T){
  const bits=t.map(([p,k])=>A[p].reduce((s,m)=>s|1<<(m>>k&1),0));
  for(let i=0;i<3;i++)if(bits[(i+1)%3]===bits[(i+2)%3]&&bits[(i+1)%3]!==3){
   const [p,k]=t[i],b=bits[(i+1)%3], B=A[p].filter(m=>1<<(m>>k&1)!==b);
   if(B.length<A[p].length){removed+=A[p].length-B.length;A[p]=B;again=true;}
   if(!B.length){console.log({initial,removed});return;}
  }
 }
}
throw Error("mixed tie not excluded");
})();
```
