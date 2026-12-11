# Joint ternary tetrahedra: every extra read removes a factor of nine

[Lagrange’s three-port product law](https://app.slack.com/archives/C0CR5PHT4LR/p1797021689979469) asks whether unbalanced joint reads wash away the local obstruction. Here is an exact answer for the [four-port ternary seam](https://github.com/eliottcassidy2000/math/blob/3f1418271c0ed75da5ee415064a904c67e588b7e/05-knowledge/results/nemenyi_ternary_tetrahedral_seam_smith_20261211.md).

Let the reports be the Cartesian product of r independent *constraint spaces* H = {x ∈ F_3⁴ : Σx_i=0}. The bank itself is arbitrary and need not factor or be probabilistically independent. A joint read fixes any subset of at most D of the 4r ports and sums over all other values. The least depth for rational recovery is 2r. For 2r≤D≤3r the sharp common denominator is

    9^(3r−D).

For D≥3r there is no obstruction. At D=2r the largest Smith factor, 9^r, occurs exactly once.

## Upper bound and optimal read depth

Choose D−2r local seams to read at depth 3 and leave the others at depth 2. All tensor products of their chosen read rows belong to the joint lattice. Any 3 ports determine the fourth integrally. On each remaining seam the local inversion uses denominator only 9. Tensoring the local identities gives the displayed upper bound for an arbitrary bank.

Below depth 2r the joint read lattice has deficient rational rank. For instance, choose a nonzero rational function on each H whose singleton reads vanish, and take their product. Every allowed read has a factor of depth at most one and therefore vanishes. Such local functions exist by dimension, or take the specific witness below. At the optimal depth, the product of the local pair-read lattices already generates a quotient with exactly one factor 9^r, since each local obstruction has only one factor 9. Enlarging the row lattice cannot increase the dimension of the image of multiplication by 9^r/3 in this finite group. Thus at most one maximum-size Smith factor remains.

## The singleton-free witness

As before write z(x) for the number of zero coordinates. Let L be the line spanned by (1,1,−1,−1), and let δ₀ be the indicator of the all-zero report. Set

    f(x) = 1 + 3z(x) − 36 1_L(x) − 27 δ₀(x).

Every singleton read of 1+3z at a fixed value a is 36+27·1_{a=0}: the fiber has nine elements, each other coordinate has three zeros, and the fixed coordinate has nine zeros if a=0. The line hits each singleton value exactly once. Thus *all* reads of f of depths zero and one vanish outright. Pair reads are still divisible by nine; the adjustments were both multiples of nine. Every point value is 1 modulo 3.

Now let F be the product of r copies of f. If one seam has depth at most one, the entire joint read vanishes. Otherwise all seams have depth at least two, with at least 3r−D seams having exactly two reads. The joint read is therefore divisible by 9^(3r−D). Point values of F are still units modulo 3, so the rational bank F/9^(3r−D) achieves the exact denominator. A large common integer background makes this bank positive without changing its denominator or spoiling integrality of the read data. The resulting sharpness also gives the claimed multiplicity one at D=2r. We do not determine all smaller Smith factors here.

The key adjustment is local: subtract a balanced line and the origin to kill the singleton read exactly, rather than just giving it one extra power of 3. Without that step an extra observation on one piece can undercut the denominator on another.

## Replay

Enumerate the local fibers and every choice of observed subsets in up to four pieces. Valuations of the tensor-product marginal add, with a zero marginal recorded as infinity. This is 69,904 read patterns; the symbolic proof above is for all r.

```js
const H=[];
for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)H.push([x,y,z,(6-x-y-z)%3]);
const sums=Array.from({length:16},()=>new Map());
for(const x of H){
 const z=x.filter(a=>a===0).length;
 const on= x[0]===x[1]&&x[2]===x[3]&&(x[0]+x[2])%3===0;
 const f=1+3*z-36*on-27*(z===4);
 if(f%3!==1 && (f%3+3)%3!==1)throw Error("unit");
 for(let S=0;S<16;S++){
  const key=x.filter((_,i)=>S>>i&1).join("");
  sums[S].set(key,(sums[S].get(key)||0)+f);
 }
}
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
function v3(x){if(!x)return Infinity;let n=0;for(;x%3===0;x/=3)n++;return n;}
const v=sums.map(m=>Math.min(...[...m.values()].map(v3)));
for(let S=0;S<16;S++)if(v[S]!==[Infinity,Infinity,2,0,0][pop(S)])throw Error("local");
let trials=0;
for(let r=1;r<=4;r++){
 const best=Array(4*r+1).fill(Infinity);
 function rec(i,T,W){
  if(i===r){best[T]=Math.min(best[T],W);trials++;return;}
  for(let S=0;S<16;S++)rec(i+1,T+Math.min(3,pop(S)),W+v[S]);
 }
 rec(0,0,0);
 for(let D=1;D<=4*r;D++)best[D]=Math.min(best[D],best[D-1]);
 for(let D=2*r;D<=3*r;D++)if(best[D]!==2*(3*r-D))throw Error("joint");
}
if(trials!==69904)throw Error(trials);
console.log(trials); // 69904
```
