# What the 64 seam patterns, order-five tilings, and 4/27 cubic numbers share

**PROVED** structural links and **FINITE-EXACT** chart census. Sampling gaps are not improvements in the physical red-edge optimum. Nothing here proves unrestricted Erdős #151 or reproves Catalan–Mihăilescu.

## 1. Two 64s: the marked cube survives, but the quotient can fail

A two-level seam assigns high/low to six named word types. An order-five staircase fixes the four arcs of its Hamilton spine and chooses the other six. Both are the same Hamming cube after naming coordinates; switching just one type is one chord reversal. The six staircase chords also have a literal decomposition into a triangle on even spine sites {0,2,4} and the complementary three-edge path 0–3–1–4. This gives two three-slot banks, not a canonical match to the two seam banks.

There is a sharp symmetry loss. Ordinary relabeling of seam letters acts regularly on the six orders. A transposition fixes eight masks. The staircase reflection (reversing positions and taking converse to keep the directed spine) fixes sixteen. Thus even that involution cannot be identified with ordinary letter reflection by a bijection of the 64 states. If an odd letter relabeling is accompanied by reversing each word, it instead preserves the two word-parity banks and does have the same cycle type as the staircase reflection. This identifies the marked mirror only; it does not make a seam 3-cycle a vertex automorphism of the marked spine. In particular the ordinary seam letter action, this modified action, and staircase mirror alone have 16, 20 and 40 orbits, respectively. These are three different quotients.

The [full-seam sampler theorem](shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md) allows a stronger test. For high/low ratio t with 2+√3<t≤4, its three failure masks are exactly the two-mark subsets of the doubled-word bank. For t>4 add all three single marks in that bank. The [physical all-ray result](ramanujan_erdos151_full_seam_physical_all_two_level_populations_20261212.md) says the actual optimum is still the reference value.

Any isomorphism of the marked cube is a coordinate permutation followed by XOR with a fixed mask: identify the image of zero and its six neighbors, then recover the rest by Hamming distances. Thus, for the failure set, it is enough to try 20 destinations for the three doubled-word bits and 64 images of zero. Quotienting all 64 tilings by literal tournament isomorphism gives 12 classes, or 10 after also identifying converse. The exact test gives:

| Sampler regime | Cube charts where failure descends to tournament classes (counted by bank and origin) | After also merging converse |
|---|---:|---:|
| 2+√3<t≤4 | 1 of 1,280 | 1 of 1,280 |
| t>4 | 0 of 1,280 | 0 of 1,280 |

The unique face-and-origin choice in the first regime sends the doubled bank to the three length-two chords 02,13,24 and sends zero to all three reversed. Its failing three masks then become the three single reversals of length-two chords from the transitive tiling. Each makes a single consecutive cyclic triple, at the beginning, middle or end of the path; all three are singleton fibers in the ordinary staircase quotient. One is self-converse and the other two are paired by converse.

Above t=4 the added failures force at least one false positive if recognition uses the ordinary class alone, and at least six if it also merges converse. For every t>2+√3, the global complement line also loses the distinction: a two-mark failing mask becomes a nonfailing four-mark mask. Coordinate reassignment or using the opposite origin cannot change that. Hence the right common object is the marked cube, with a one-regime exceptional quotient, not a universal invariant of the merged metagraph. This refines the archived [marked-vs-merged distinction](metagraph_20261020_closed_open_tilings_pure_blue_alphabet.md) and [64-to-12 tiling census](bit_level_engine_s323.out).

## 2. A literal order-four discriminant, inside order 27

For a tournament with adjacency matrix A, use the out-Laplacian L=diag(outdegrees)−A. Constants lie in its kernel. On the quotient by constants, an order-four tournament has a three-dimensional operator Q, with Q_ij=L_ij−L_3j for i,j=0,1,2. Trace is six. Writing its characteristic polynomial at t=x+2 gives x³+ax+b, with discriminant −(4a³+27b²). A formula with unsquared b is using b as the square of the constant coefficient, not as the coefficient itself.

| Order-four tournament | Depressed cubic | Discriminant |
|---|---|---:|
| Transitive | x³−x | +4 |
| Source above a directed triangle | x³−1 | −27 |
| Sink below a directed triangle | x³+1 | −27 |
| Strong | x³+x | −4 |

The computation uses a=−tr((Q−2I)²)/2, b=−tr((Q−2I)³)/3 and checks every labeled orientation. Thus the 27-value distinguishes an actual operation: removing the source or sink leaves a cyclic triangle. The 4-value does not distinguish transitive from strong unless its sign is retained.

Now orient F₂₇ by declaring x→y when y−x is a nonzero square. In this Paley tournament each vertex has 13 out-neighbors, each pair has six common out-neighbors, and, by reversal, likewise for in-neighbors. The replay below checks those facts directly in F₃[t]/(t³−t−1). Each out-neighborhood is 6-regular as a tournament, so it contains 13·binom(6,2) transitive triples; the rest are cyclic. Every transitive four-set counts once by its source. Counting source-over-cycle and sink-under-cycle in the same way gives exact counts **5,265, 2,457, 2,457, 7,371** in the order of the table. Here order 27 is the actual ambient vertex set.

A second structural bridge uses the same matrix. As AAᵀ=7I+6J and A+Aᵀ=J−I, on the zero-sum space A²+A+7I=0. The nontrivial Laplacian eigenvalues solve P(t)=t²−27t+189, whose discriminant is −27. Its two quadratic roots occur with equal multiplicities, since the rational characteristic polynomial is invariant under their conjugation. More explicitly P(3x+15)=9(x²+x+1), and P(3x+12)=9(x²−x+1). These are the quadratic factors of the order-four source and sink cubics, transported by those affine maps, not a correspondence of whole spectra.

## 3. Where Catalan's 8 and 9 enter, and where they do not

* **Tournaments.** The automorphism x↦x³ of Paley(F₂₇) fixes F₃, which is itself a cyclic triangle. Its other eight orbits are cyclic triangles too, since a nontrivial rotation is an automorphism of each three-set. This makes **eight nonfixed triangles plus one fixed-field triangle**, a partition into nine. For extension degree three over F_q the number of nonfixed orbits is (q³−q)/3, equal to q²−1 only when q=3. There are exactly **24 Frobenius-invariant four-sets**: one nonfixed orbit plus one of three fixed vertices. A fixed vertex sees each nonfixed orbit uniformly and has one out-neighbor within F₃, so it dominates exactly four of the eight nonfixed orbits. Thus the invariant four-sets give 12 sources and 12 sinks, and all 24 have discriminant −27. Moreover the order-four transitive depressed cubic x³−x above is precisely the fixed-point polynomial of this Frobenius.
* **Seam.** In the positive two-heavy Pell family, absolute sampler gap one is m²−4mn+n²=1. Rewrite as **(m−n)²−2mn=1**: the square of the population imbalance and twice the cross-contact product are consecutive. By [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048), 2mn is a nontrivial perfect power exactly at the pair (m,n)=(4,1) on this ray, because then and only then 2mn=8 and (m−n)²=9. The other Pell decomposition, (m−2n)²−3n²=1, has no such pair: its lower term cannot be 8. There is also a polynomial map: whenever 2mn=u³, associate x³−3ux+2(m−n). Its discriminant equals −108 times the sampler gap. The unit-gap ray therefore yields the cubic x³−6x+6 exactly at (4,1). This gives a new observable for the archived [8–9 black-bundle switch](metagraph_catalan_89_switch_20261201/README.md); it does not identify the bundle and contact statistics.
* **Cubic coefficients.** If an integral depressed cubic has absolute discriminant 108=4·27, then reducing modulo 27 and 4 gives 3|a and 2|b. Put a=−3u,b=2v to get Δ/108=u³−v²=±1. Apart from trivial terms 0 and 1 and the negative root u=−1, Mihăilescu gives (u,|v|)=(2,3). The complete list is x³+3x, x³±2, x³−3x, x³−6x±6. The last two cubics are the genuine consecutive-power cases. They are not the order-four Laplacian cubics in the table.

## Replays

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m);};
const tri=[[0,2],[2,4],[0,4]],path=[[0,3],[1,4],[1,3]],C=[...tri,...path];
const pc=x=>x.toString(2).replaceAll("0","").length;
const perms=a=>a.length?a.flatMap(x=>perms(a.filter(y=>y!==x)).map(p=>[x,...p])):[[]];
const P=perms(R(5)),U=perms(R(3)),S=perms(R(3));
const keys=R(64).map(mask=>{
 const A=R(5).map(()=>R(5).map(()=>0));
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++){
  const i=C.findIndex(([x,y])=>a===x&&b===y),rev=i>=0&&Boolean(mask>>i&1);
  A[rev?b:a][rev?a:b]=1;
 }
 function canon(flip){
  return Math.min(...P.map(p=>{let z=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)z=2*z+(A[p[i]][p[j]]^flip);return z;}));
 }
 const k=canon(0),v=canon(1);return [k,Math.min(k,v)];
});
const W=U.map(p=>p.join(""));const ppar=p=>p.reduce((n,x,i)=>n+p.slice(0,i).filter(y=>y>x).length,0)&1;
const map=(g,twist)=>U.map(w=>W.indexOf((twist&&ppar(g)?w.slice().reverse():w).map(x=>g[x]).join("")));
const apply=(m,p)=>p.reduce((z,j,i)=>z|((m>>i&1)<<j),0);
const mir=C.map(([a,b])=>C.findIndex(([x,y])=>x===4-b&&y===4-a));
const act=(P)=>R(64).reduce((q,m)=>q+ +(Math.min(...P.map(p=>apply(m,p)))===m),0);
const orbits=[act(U.map(g=>map(g,false))),act(U.map(g=>map(g,true))),act([R(6),mir])];
const out=[];
for(let h=0;h<2;h++){
 const stats={};
 for(let i=0;i<2;i++){
  let exact=0,lmin=64;const pairs=[];
  for(let D=0;D<64;D++)if(pc(D)===3)for(let b=0;b<64;b++){
   const E=R(64).filter(x=>!(x&~D)&&(pc(x)===2||h&&pc(x)===1)).map(x=>x^b);
   const K=new Set(E.map(x=>keys[x][i])),L=R(64).filter(x=>K.has(keys[x][i])&&!E.includes(x)).length;
   exact+=+(L===0);lmin=Math.min(lmin,L);
   if(L===0)pairs.push([D,b]);
  }
  stats[i]={exact,lmin,pairs:pairs.slice(0,10)};
 }
 out.push(stats);
}
const bins=R(2).map(i=>Object.values(keys.reduce((m,K)=>(m[K[i]]=(m[K[i]]||0)+1,m),{})).sort((a,b)=>a-b));
ck(JSON.stringify(orbits)==="[16,20,40]","symmetry orbit sizes");
ck(JSON.stringify(out.map(row=>Object.values(row).map(s=>[s.exact,s.lmin])))==="[[[1,0],[1,0]],[[0,1],[0,6]]]","all cube charts");
ck(JSON.stringify(out[0][0].pairs)==="[[35,35]]","unique exact chart");
console.log({mir,orbits,bins,out});
```

```js
const Q=n=>Array.from({length:n},(_,i)=>i),pairs=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
const H={};
for(let b=0;b<64;b++){
 const A=Q(4).map(()=>Q(4).map(()=>0));
 pairs.forEach(([u,v],i)=>{if(b>>i&1)A[v][u]=1;else A[u][v]=1;});
 const L=A.map((a,i)=>a.map((v,j)=>i===j?a.reduce((r,t)=>r+t,0):-v));
 const M=Q(3).map(i=>Q(3).map(j=>L[i][j]-L[3][j]-2*+(i===j)));
 const aa=-M.reduce((s,row,i)=>s+row.reduce((t,v,j)=>t+v*M[j][i],0),0)/2;
 const bb=-M.reduce((s,row,i)=>s+row.reduce((t,v,j)=>t+v*M[j].reduce((r,w,k)=>r+w*M[k][i],0),0),0)/3;
 const k=aa+","+bb;H[k]=(H[k]||0)+1;
}
if(H["-1,0"]!==24||H["1,0"]!==24||H["0,-1"]!==8||H["0,1"]!==8)throw Error("four-tournament cubics");
console.log(H);
const X=n=>Array.from({length:n},(_,i)=>i);
const check=(x,s)=>{if(!x)throw Error(s);},m=x=>(x%3+3)%3;
const coeff=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)];
const enc=a=>m(a[0])+3*m(a[1])+9*m(a[2]);
const dif=(x,y)=>enc(coeff(x).map((a,j)=>a-coeff(y)[j]));
function mul(x,y){
 const a=coeff(x),b=coeff(y),c=[0,0,0,0,0];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];
 for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}
 return enc(c);
}
const V=X(27),sq=new Set(V.slice(1).map(v=>mul(v,v))),e=(x,y)=>+(sq.has(dif(y,x)));
check(sq.size===13&&V.every(a=>V.every(b=>a===b||e(a,b)+e(b,a)===1)),"Paley signs");
const d=V.map(a=>V.reduce((z,b)=>z+e(a,b),0));
check(d.every(x=>x===13),"degree");
check(V.every(a=>V.every(b=>a===b||V.filter(v=>e(a,v)&&e(b,v)).length===6)),"common out");
const bins=[0,0,0,0];
for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++)for(let f=c+1;f<27;f++){
 const W=[a,b,c,f],s=W.map(x=>W.reduce((z,y)=>z+e(x,y),0)).sort().join("");
 const k=["0123","1113","0222","1122"].indexOf(s);check(k>=0,"four scores");bins[k]++;
}
const g=x=>mul(x,mul(x,x)),seen=new Set(),o=[];
check(V.every(a=>V.every(b=>e(a,b)===e(g(a),g(b)))),"Frobenius arrow");
for(const a of V)if(!seen.has(a)){
 let u=a,C=[];do{C.push(u);seen.add(u);u=g(u);}while(u!==a);
 if(C.length===3)check(e(C[0],C[1])+e(C[1],C[2])+e(C[2],C[0])!==1&&e(C[0],C[1])+e(C[1],C[2])+e(C[2],C[0])!==2,"triangle cycles");
 o.push(C.length);
}
check(bins.join()==="5265,2457,2457,7371"&&o.filter(z=>z===3).length===8&&o.filter(z=>z===1).length===3,"classification");
console.log({bins,orbits:o.sort()});
```
