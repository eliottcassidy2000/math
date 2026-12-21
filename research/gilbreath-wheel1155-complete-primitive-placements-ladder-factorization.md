# Complete primitive placement ladder: every optimum is a product of binary and ternary geometry

Continues the [span12 diamond packing](https://github.com/eliottcassidy2000/math/blob/29b2e3ffa4a51c76a0cd9d6af007341c78a8f715/research/gilbreath-wheel1155-span12-jump-primitive-diamond-72-placement.md) and Euler's [primitive factors through18](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md). This uses the fixed 527→622, span625, fourth-row frame.

**Theorem (exact finite classification).** All local ambiguity groups of span≤39 reduce to 315 primitive marked groups. Their possible spans are precisely

```
6,12,13,14,15,16,17,18,20,21,22,23,25,28,30,31,33,39.
```

A group is primitive when no common interior marked state exists at the same physical span and observation index for every path in the group. The catalogue has 114,473 ambiguous groups before this reduction. The largest local primitive factor is four, only at spans18 and21. Beyond21 all new primitive factors are at most three.

```
span  marked instances  distinct raw lists  max factor
 6        5                    1              2
12       58                    2              2
13        3                    1              2
14        4                    1              2
15       75                    3              3
16        6                    1              2
17        2                    1              2
18       77                    5              4
20        2                    1              3
21        5                    1              4
22       11                    3              3
23       10                    2              2
25       11                    3              3
28        2                    2              3
30       20                    4              2
31        8                    4              2
33        2                    2              3
39       14                    4              3
```

A primitive placement is the set of physical intervals and their multiplicities (not the raw label word or unmarked hidden states). On every cutoff 5..39, **all distinct optimal primitive placements form an exact Cartesian product of small choice registers**. Here is the entire compressed ladder; b and t are the numbers of binary and ternary registers, q the number of four-choice registers. Their product is the number of placements, not the size of a fiber.

| Cutoff | Maximum fiber | Optimal placements | b,t,q | Mandatory primitive intervals |
|---:|---:|---:|---:|---:|
| 5 | 1 | 1 | 0,0,0 | 0 |
| 6–11 | 8 | 1 | 0,0,0 | 3 |
| 12 | 32768 | 72 | 3,2,0 | 10 |
| 13 | 65536 | 288 | 5,2,0 | 9 |
| 14 | 65536 | 512 | 5,0,2 | 9 |
| 15 | 1990656 | 64 | 6,0,0 | 12 |
| 16–17 | 1990656 | 128 | 7,0,0 | 11 |
| 18–19 | 84934656 | 768 | 8,1,0 | 12 |
| 20 | 84934656 | 1536 | 9,1,0 | 11 |
| 21–27 | 150994944 | 384 | 7,1,0 | 13 |
| 28–30 | 226492416 | 192 | 6,1,0 | 14 |
| 31–38 | 226492416 | 576 | 6,2,0 | 13 |
| 39 | 339738624 | 288 | 5,2,0 | 14 |

In particular, cutoff14 adds no multiplicity but changes both old three-way placement registers into four-way ones. The new intervals are 238–252 and343–357, both of span14, with literal alternatives 35132/53132. They occur in the same 105-spaced pair of clusters as the earlier three-way choices. The factor16/9 thus appears twice in distinct mechanisms: first in the number of placements at 13→14, then in the maximum fiber at 20→21.

The later multiplicative jumps have mandatory physical locations, not just examples:
- At cutoff21 **every** optimum uses the two quaternary intervals 235–256 and340–361, exactly 105 apart. They have alternatives 335424,353424,515424,533424. The third possible span21 position 445–466 never occurs in an optimum. The gain over cutoff20 is (4/3)^2=16/9.
- At cutoff28 **every** optimum uses the ternary interval 492–520. Its gain is 3/2, and the placement count halves.
- At cutoff39 **every** optimum uses the ternary interval 112–151. Its gain is again 3/2, and the placement count halves. The other available primitive span39 position 7–46 is never required in the fixed-frame optimum.

The intermediate cutoffs can acquire new optimal placement options without raising the multiplicity or extending the length set. For example cutoff31 introduces a new ternary placement group and a new binary group while the maximum stays fixed. This separates the price of a local fiber from the combinatorial entropy of where that fiber may be placed.

## Exact algorithm and finite certificate

Use Euler's [primitive group replay](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) through the loop that constructs P, changing the condition u+y<=18 to u+y<=39. P retains exactly the groups with no common interior seam, so every other local group factors uniquely along its common marked cuts into primitive groups or ordinary one-gap moves. Use its S,T,id,span objects, and the following exact marked-interval transfer. (Ordinary gaps are retained only when their span is within the cutoff.)

```js
if(P.length!==315)throw Error("primitive census");
const keys=[...new Set(P.map(g=>[g.from,g.to,g.paths.length].join()))].sort((a,b)=>+a.split(",")[0]-+b.split(",")[0]),
 ix=new Map(keys.map((x,i)=>[x,i])),
 G=S.map((_,i)=>T[i].flat().map(j=>({j,c:1n,bit:0n,u:S[j][1],len:1})));
for(let p of P){let i=id.get(p.start.join());G[i].push({j:id.get(p.end.join()),u:p.to-p.from,c:BigInt(p.paths.length),bit:1n<<BigInt(ix.get([p.from,p.to,p.paths.length].join())),len:p.paths[0].length})}
let initial=new Set;
function init(p,E,s,k){if(k===4){initial.add(id.get([p,...E].join()));return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let x=g,A=[g];for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1)}}
init(527,[],0,0);
const V=S.map((x,i)=>[span(x[0]),i]).filter(([s])=>s>=4&&s<=625).sort((a,b)=>a[0]-b[0]),targets=V.filter(([s])=>s===625).map(x=>x[1]);
function run(K){
 let F=S.map(()=>0n),R=S.map(()=>0n);for(let i of initial)F[i]=1n;for(let i of targets)R[i]=1n;
 for(let [s,i] of V)if(F[i])for(let e of G[i])if(e.u<=K&&s+e.u<=625){let z=F[i]*e.c;if(z>F[e.j])F[e.j]=z}
 for(let [s,i] of V.slice().reverse())for(let e of G[i])if(e.u<=K&&s+e.u<=625){let z=R[e.j]*e.c;if(z>R[i])R[i]=z}
 let best=targets.reduce((s,i)=>F[i]>s?F[i]:s,0n);
 const D=S.map(()=>null),L=S.map(()=>0n);
 for(let i of initial)if(R[i]===best){D[i]=new Set([0n]);L[i]=16n}
 for(let [s,i] of V)if(D[i])for(let e of G[i])if(e.u<=K&&s+e.u<=625&&F[i]*e.c*R[e.j]===best){
  if(!D[e.j])D[e.j]=new Set;for(let x of D[i])D[e.j].add(x|e.bit);L[e.j]|=L[i]<<BigInt(e.len)
 }
 let M=new Set,L2=0n;for(let i of targets)if(F[i]===best&&D[i]){for(let x of D[i])M.add(x);L2|=L[i]}
 let n=M.size,masks=[...M],counts=keys.map((_,i)=>masks.filter(b=>b>>BigInt(i)&1n).length),opt=counts.map((x,i)=>i).filter(i=>counts[i]>0&&counts[i]<n);
 let g=opt.map(i=>opt.filter(j=>i!==j&&masks.filter(x=>(x>>BigInt(i)&1n)&&(x>>BigInt(j)&1n)).length*n!==counts[i]*counts[j])),seen=new Set(),C=[];
 for(let i of opt)if(!seen.has(i)){let q=[i];seen.add(i);for(let t=0;t<q.length;t++)for(let j of g[opt.indexOf(q[t])])if(!seen.has(j)){seen.add(j);q.push(j)}C.push(new Set(masks.map(b=>q.filter(i=>b>>BigInt(i)&1n).join())).size)}
 let a=[];for(let i=0;L2;i++,L2>>=1n)if(L2&1n)a.push(i);
 if(C.reduce((a,b)=>a*b,1)!==n)throw Error("hidden placement dependence");
 return {K,best:best.toString(),count:n,factors:C.sort((a,b)=>a-b),must:counts.filter(x=>x===n).length,L:[a[0],a.at(-1),a.length]};
}
for(let K=5;K<=39;K++)console.log(run(K));
```

The forward and backward products select exactly the edges of some globally maximizing marked path. Their placement masks are enumerated without multiplicity, so no multiple count from alternate connectors is introduced. The factorization test connects two optional event indicators when their exact pair counts rule out independence. Distinct projections onto these connected components give an injective product address; equality of the product of projection cardinalities with the actual total proves full (not just pairwise) independence. This gives the stated Cartesian products.

The calculations are finite wheel-admissible integers. They neither identify all arbitrary full leading-exit fibers nor imply actual consecutive-prime realizability.
