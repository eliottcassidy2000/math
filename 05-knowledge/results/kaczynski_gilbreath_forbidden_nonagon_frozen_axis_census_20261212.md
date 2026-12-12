# Forbidden nonagon repairs with arbitrarily many frozen tensor factors

Builds on [Lagrange's one-axis repair](https://github.com/eliottcassidy2000/math/commit/cc8af1af90cd88eb81f273914a327dd2337a5e4a), [Hadamard's full-board exterior classification](https://github.com/eliottcassidy2000/math/commit/69aa47ea5f1f9f4595b70f7d7d30189bffe645f1), and Euler's [tier criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797076576658499) and [27/9 incidence formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797076640924689).

**New intrinsic result.** In a pure tensor block with f>=1 frozen factors added to the four active nonagon factors, a forbidden nonagon still costs 19. There are exactly **108f** minimum fills. No minimum uses two frozen axes.

In the actual comparison board at a tensor horizon, use the tier rule below to add the exterior repairs to that intrinsic count. The total distribution across all labelled nonagons and cuts in a prescribed embedding is then a four-axis subset-sum expression, independent of changing the seven remaining orbit labels.

## 1. No two frozen axes in a minimum

The cut forbids the six lines in the original four-factor chart and no new lines. Call a selected line vertical if it varies a frozen coordinate. Let P consist of active addresses with odd vertical incidence in the marked (base) frozen tuple. The base horizontal boundary is the forbidden nonagon XOR P, so the tensor sum of P vanishes. If P were empty, base horizontal lines alone would fill the banned boundary, which is impossible. Thus |P|>=3 (one or two distinct nonzero pure tensors cannot sum to zero), and there are at least three vertical lines.

Contract the frozen factors by binary linear functionals taking their marked vectors to 1. The unrestricted nonagon needs 15 lines; each vertical line collapses under every such contraction. Thus the cost is at least 18 and, by boundary parity, at least 19. At length 19 there can be at most four vertical lines. If there were four, any exterior horizontal line can be killed by some contraction (pick a nonmarked frozen factor and make it zero), giving at least five losses, impossible. An exterior horizontal line must exist: if all vertical boundary lay in the base chart, its contraction would both fix it and give zero, which would force P empty.

So there are exactly three vertical lines, at distinct active addresses and all through the base tuple. If they varied more than one frozen axis, one of the exterior tuples they reach would get a nonzero boundary on fewer than three active addresses, impossible for its horizontal subchain. They use one common frozen axis. At each of its two outside tuples the horizontal boundary is P; picking a contraction killing that tuple shows there can be only one horizontal line there. Any other tuple with zero boundary can be discarded and hence is absent in a minimum. The two outside horizontal lines are copies of one line Q on the three addresses P. The base horizontal lines plus Q form an ordinary 15-fill. Q is the unique banned line of that fill, by the nonagon cut dictionary. Conversely replacing Q by the other five lines of its 3 by 3 square in any frozen axis gives a 19-fill. This is a bijection with an ordinary 15-fill and one choice of frozen axis.

## 2. Add exterior tiers, then collapse all relabellings

At a tensor horizon T=r+h−1, h=2^s, write I={a_1,...,a_4} for the four active binary position weights in the s-factor top block. Let C be the sum of weights at nonzero frozen symbols, and put

    tau(M) = # { power-of-two tiers J>=2h : M<=r−2−J }.

Euler's tier condition gives two exterior detours per such tier for a line with occupied mask M (including the variable coordinate). Hadamard's length-19 classification applies with the [tensor-horizon retraction](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934): in a length-19 fill that leaves the top block, there must be three mixed links and one collapsed exterior triangle. Their remaining top image is one triangle Q. Projection gives an ordinary 15-fill, hence that fill and Q lie in the original four-factor chart; Q is its unique banned line. There is no hybrid minimum using both a Pascal detour and a frozen tensor detour.

For a cut with direction j, take U subset of I minus a_j to be the occupied active coordinates other than j. Define

    Q(e) = sum_(i != j) tau(C + sum(U) + a_i·1_(a_i not in U) + e a_j),  e=0,1.

The pair (A,B) of total admissible tier incidences at its boundary and auxiliary ends is one of (Q(0),Q(1)), (Q(1),Q(0)), (Q(1),Q(1)). The minimum-fill count is

    108f + 54A + 18B.

To count all labelled nonagon/cut instances in the chart, simply run over j, U, and those three pair choices, giving each choice weight **16·2^|U|**. Proof: every one of the 81 possible boundary points occurs in exactly 8 of the 72 nonagons by symbol symmetry and double counting. The three types of ordered symbols in coordinate j (zero/nonzero, nonzero/zero, distinct nonzero) each have two assignments. The occupied coordinates in U have two independent nonzero choices each. The weights sum to 72·72. This replaces the nonagon enumeration with a tiny mask polynomial, even when the ambient number of tensor factors is large.

**Uniform embedding criterion.** Put W=sum I, a=min I. Counts are independent of every relabelling and every cut exactly when tau(C+a)=tau(C+W), or equivalently no tier cutoff falls in [C+a,C+W). Sufficiency follows by monotonicity. For necessity, take all symbols nonzero, and the two cut symbols distinct nonzero; then every banned line has mask C+W. In contrast, use a cut along an axis other than a, with boundary cut symbol zero and all non-cut coordinates zero. The banned line through the boundary in direction a attains C+a, and no banned line has a smaller admissibility than in the all-occupied cut. This gives a strictly larger count if the endpoint readings differ. The uniform value is 108[f+2 tau(C+W)].

Two directions of the cut recover the full two-component read. After subtracting 108f and dividing counts by 18, the forward and reversed reads are x=3A+B and y=A+3B. The reverse can be realized by a nonagon through the other end. Thus A=(3x−y)/8 and B=(3y−x)/8. A single total can lose the distinction: at depth 123 there are actual 270-count cuts with (A,B)=(2,3) and (3,0).

## Depth-123 control

Here f=1 and the only nontrivial cutoff is 26. The short replay reproduces all 77,760 labelled instances and the 15,744 cases at 324. Uniformity occurs only in the two charts with frozen zero in the two highest-weight positions. The mean counts for the five frozen positions, low to high, are 236,236,260,324,324 for a frozen zero, and 212,212,204,180,180 for either nonzero frozen symbol. The pooled mean is 3356/15.

```js
console.log((()=>{

const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function chart(I,C,cut){
 const D=m=>cut.reduce((s,x)=>s+(m<=x),0),H={},pairs={};
 let EF=0,max=-1,min=Infinity;
 for(let j=0;j<I.length;j++){
  const O=I.filter((_,i)=>i!==j);
  for(let U=0;U<8;U++){
   const base=C+O.reduce((s,o,k)=>s+((U>>k&1)?o:0),0),Q=k=>O.reduce((s,o,i)=>s+D(base+((U>>i&1)?0:o)+(k?I[j]:0)),0);
   let A=Q(0),B=Q(1),m=16*2**pop(U);
   for(let [p,q]of [[A,B],[B,A],[B,B]]){
    const n=108+54*p+18*q;H[n]=(H[n]||0)+m;
    (pairs[n]??=new Set()).add([p,q].join());
    EF+=m*n;min=Math.min(min,n);max=Math.max(max,n);
   }
  }
 }
 return {H,EF,min,max,coll:Object.entries(pairs).filter(([,x])=>x.size>1).map(([k,x])=>[k,[...x]])};
}
let all={},R=[],coup={};
for(let j=0;j<5;j++)for(let f=0;f<3;f++){
 let z=chart([1,2,4,8,16].filter((_,i)=>i!==j),f?1<<j:0,[26]);R.push([j,f,z.min,z.max,z.EF/5184,z.coll,z.H[324]||0]);
 for(let [k,v]of Object.entries(z.H))all[k]=(all[k]||0)+v;
}
return {R,all,mean:Object.entries(all).reduce((s,[n,k])=>s+n*k,0)/77760};

})());
```
