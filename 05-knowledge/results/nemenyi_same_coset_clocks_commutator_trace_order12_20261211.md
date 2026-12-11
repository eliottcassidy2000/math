# A length-twelve spectral commutator for the same-coset clocks

[Euler’s same-coset control pair](https://app.slack.com/archives/C0CR5PHT4LR/p1797021970064639) puts two products on Z/p² × Z/p: ordinary addition and (x,y)(x′,y′)=(x+(1+p)^y x′,y+y′). They give the same set of marked left cosets and the same labeled support-to-subgroup-set read. The corresponding [two-bank graph](https://github.com/eliottcassidy2000/math/blob/590bf6815ed32ef9c1e2bb2e37067d1ac9c409b4/05-knowledge/results/nemenyi_two_bank_clock_involution_spectrum_20261211.md), however, hears the commutator in the three-point clock O=(1,a,b), a=(1,0), b=(0,1), at exactly length twelve.

**Theorem.** For every odd prime p the marked clock on either product, at read order three, gives the same forced move of 6p³ reports. On the full comparison graph with the binary marker, their adjacency traces agree through degree 11. At degree 12 the abelian trace exceeds the nonabelian trace by exactly 864p³. Both graphs have 12p³ vertices. In particular the fourth-trace involution detector is blind on these two products, but the full spectra are not.

## Six layer states and an integral lift

The three increments generate the whole group: they include b and a⁻¹, and the orbit product telescopes. Use the base comparison graph with the binary marker suppressed. As before, at (i,y,0) the choices are (i,y,1), (i−1,y,1), and (i−1,yδ_i,1), with δ_i=p_i⁻¹p_(i−1) and y a suffix in the whole group. Reverse edges carry inverses. This is a graph on six layer states with right multiplication labels. A closed layer walk closes at every suffix if its label product is the identity and closes at none otherwise.

Count layer walks once in the integer group with coordinates (u,v,w) and product

    (u,v,w)(u′,v′,w′) = (u+u′, v+v′, w+w′+vu′).

Send (u,v,w) to (u mod p²,v mod p) in the abelian model, or to (u+pw mod p²,v mod p) in the nonabelian model. These are homomorphisms: (1+p)^y=1+py mod p². The lifted clock points are (0,0,0), (1,0,0), (0,1,0); the lifted group computations therefore give the actual edge labels in both models. Testing the relevant identity *after* the lift preserves the order of multiplication that the coset census discards.

## Exact short-walk obstruction

The recurrence below sums closed layer walks by their integer labels at every length through twelve. On these closed layer walks |u|,|v|≤6. With u=v=0 the only labels before length twelve are w=0 (odd lengths have no closed walks). At length twelve there are 186714 occurrences with w=0 and 216 each with w=±1. For p≥7 a label that closes in either model must have u=v=0, since reduction mod p gives that condition and the integer coordinate bounds force exact equality. At length twelve exactly the 432 nonzero central labels fail to close in the nonabelian model. For p=3 and 5 the same comparison follows by direct reduction of all the labels counted by the *same* six-layer recurrence, allowing possible u or v multiples of p. No large graph or floating arithmetic is needed. Each surviving closed layer walk contributes p³ to the base adjacency trace.

Adding the binary marker takes the Cartesian product with K₂. Its adjacency matrix is a sum of two commuting tensor factors. The lower trace differences vanish, so the first nonzero difference is multiplied by two and remains at length twelve. This yields the stated 864p³. The proof uses a finite exact walk count uniformly in p; it makes no claim about a general reconstruction theorem for clock products.

```js
const T=12, inv=([u,v,w])=>[-u,-v,-w+u*v];
const mul=([u,v,w],[a,b,c])=>[u+a,v+b,w+c+v*a];
const O=[[0,0,0],[1,0,0],[0,1,0]], E=Array.from({length:6},()=>[]);
for(let i=0;i<3;i++){
 const j=(i+2)%3,d=mul(inv(O[i]),O[j]);
 for(const [k,g] of [[i,[0,0,0]],[j,[0,0,0]],[j,d]]){
  E[2*i].push([2*k+1,g]);E[2*k+1].push([2*i,inv(g)]);
 }
}
const loops=Array.from({length:T+1},()=>new Map());
for(let r=0;r<6;r++){
 let f=new Map([[r+",0,0,0",1]]);
 for(let t=0;t<=T;t++){
  const next=new Map();
  for(const [key,b] of f){
   const [i,u,v,w]=key.split(",").map(Number);
   if(i===r){const s=[u,v,w].join(",");loops[t].set(s,(loops[t].get(s)||0)+b);}
   if(t<T)for(const [j,g] of E[i]){
    const s=[j,...mul([u,v,w],g)].join(",");next.set(s,(next.get(s)||0)+b);
   }
  }
  f=next;
 }
}
function test(p){
 const trace=(n,flag)=>[...loops[n]].reduce((s,[h,b])=>{
  const [u,v,w]=h.split(",").map(Number);return s+((u+(flag?p*w:0))%(p*p)===0&&v%p===0?b:0);
 },0);
 return loops.map((_,n)=>trace(n,true)-trace(n,false));
}
const pure=loops.map(a=>[...a].filter(([k])=>k.startsWith("0,0,")).sort());
const bound=loops.reduce((z,L)=>[...L.keys()].reduce((z,k)=>k.split(",").map(Number).map((n,j)=>Math.max(z[j],Math.abs(n))),z),[0,0,0]);
if(bound[0]!==6||bound[1]!==6)throw Error("coordinate bound");
for(let t=0;t<12;t++) if(pure[t].some(([k])=>k!=="0,0,0"))throw Error("early central return");
if(JSON.stringify(pure[12])!==JSON.stringify([["0,0,-1",216],["0,0,0",186714],["0,0,1",216]]))throw Error("length twelve");
for(const p of [3,5])if(test(p).some((x,t)=>x!==(t===12?-432:0)))throw Error("small prime");
console.log({bound,pure,tests:[3,5,7].map(p=>[p,test(p)])});
```

Archive draws: the [same-torsion curve fibers](https://github.com/eliottcassidy2000/math/commit/c53b407b72bcbd61c9a854fd9bf2056a3587780f) distinguish a retained group read from what it does not reconstruct; the [2019 self-converse spectrum audit](https://github.com/eliottcassidy2000/math/commit/9008539c5c87b5f2a27967b5e48f4521b7e64c2c) motivates the first separating trace; the [class-two pro-p chart](https://github.com/eliottcassidy2000/math/commit/c9da93d764432a468c4d88ccc199497a94d4c13d) suggests keeping the central coordinate before reduction.
