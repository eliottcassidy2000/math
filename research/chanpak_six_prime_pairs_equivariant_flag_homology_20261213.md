# Where the seven-rotation acts on the six Chan–Pak flags

For the five bare archival prime pairs and the first distinguished pair, take the transitive flag complex: a face is **any transitive subtournament**, not only a transitive triangle. The order-seven rotation sends i to i+1 in each seven-bank and fixes the distinguished vertex when present. We compute the action on reduced homology over F₂, not merely the Betti numbers.

Write 1 for the trivial module and U,V for the two dimension-three irreducible modules over F₂. Their minimal polynomials are x³+x+1 and x³+x²+1. For the following representative upper boards the full list of nonzero reduced homology modules is:

| Prime p | Degree | Rotation module |
|---:|---:|:---|
| 2,158,693 | 3 | 2·1 ⊕ U ⊕ V |
| 2,163,467 | 3 | 1 |
| 3,513,421 | 3 | 2·1 ⊕ U ⊕ V |
| 3,520,009 | 3 | 2·1 ⊕ U ⊕ V |
| 3,550,843 | 1 | 1 |
| 9,777,541 | 2 | 2·1 ⊕ U ⊕ V |
| 9,777,541 | 3 | 2·1 |
| 9,777,541 | 4 | 1 |

The first five masks are from [the paired-witness archive](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de); the sixth is the [first distinguished upper endpoint](https://github.com/eliottcassidy2000/math/commit/0ab314f07a462c2c8aa9494850bb7e990c338c2c) (carousel interiors with steps 4,5,6 in both blocks, one forward matching, first bank→v→second bank). The five lower representative boards have respectively reduced Betti data β₃=4; β₃=3; β₃=4; β₄=1; and (β₂,β₃)=(1,2). The sixth lower board is contractible by the spine cut-link argument: the link of the apex is the nerve of the intervals of valid cuts, one closed interval per spine vertex. They form a connected union because there is a zero followed by a one; all intersections are intervals or empty. Both the spine simplex and the apex cone are contractible and meet in this contractible link.

Two differences are visible beyond cycle counts. At 2,163,467 the action is free on the flag (a fixed nonempty face would contain an entire cyclic bank) and gives a genuine seven-sheet quotient, yet it acts **identically** on all mod-two homology upstairs. Compare [Hardy's fundamental-group computation](https://github.com/eliottcassidy2000/math/commit/9b5442a910a6845a85569ccfa3287456c120bdd0), in which the quotient has π₁=C₇. At the distinguished endpoint the action is nonfree, since there is a fixed vertex, and the genuinely moving homology belongs to **degree 2 only**: all the higher classes are fixed. Thus a rotation on arcs, a deck group, a homology representation, and a perfect horn loop are genuinely different registers.

## Exact computation

Over F₂, x⁷−1 splits into the three coprime factors above. Use their Chinese-remainder idempotents (binary coefficient masks 127,23,105), apply each idempotent to every oriented incidence column, and compute its projected chain dimension and boundary ranks. There is no sign issue mod two. The idempotents commute with boundary, so the difference of dimensions is the corresponding isotypic homology dimension. The repeated degrees and the displayed module multiplicities are verified below. Reversing the rotation generator can swap the names U and V, which have equal multiplicity here.

```js
const boards=[[398,796,1592,3184,6241,12355,8327,5438,10876,5369,10611,4839,9551,2719],[406,812,1624,3121,6242,12357,8331,2878,5756,11385,6387,12647,8911,1439],[910,1820,3640,7280,14433,12483,8583,13342,10428,4600,9073,1763,3399,6671],[2446,4892,9784,3312,6497,12867,9351,2870,5740,11353,6323,12646,8909,1435],[910,1820,3640,7280,14433,12483,8583,1822,3644,7288,14449,12515,8647,911],[16624,16737,16963,17415,18446,20508,24632,14462,12541,8699,1015,1903,3679,7231,16256]];
function rem(a,b){while(a&&Math.clz32(a)<=Math.clz32(b))a^=b<<(Math.clz32(b)-Math.clz32(a));return a;}
const factors=[3,11,13];
const E=factors.map((f,i)=>Array.from({length:128},(_,j)=>j).find(a=>factors.every((d,k)=>rem(a,d)===+(i===k))));
function gr(v){const M=new Map();for(let x of v)while(x){let i=x.toString(2).length-1;const q=M.get(i);if(q===undefined){M.set(i,x);break;}x^=q;}return M.size;}
function ranktable(A){
 const n=A.length,F=Array.from({length:n+1},()=>[]),ok=new Uint8Array(1<<n);ok[0]=1;F[0].push(0);
 for(let s=1;s<1<<n;s++){let b=0;for(let t=s;t;t&=t-1){const a=t&-t;if(!(A[31-Math.clz32(a)]&s)){b=a;break;}}if(!b||!ok[s^b])continue;ok[s]=1;let d=0;for(let t=s;t;t&=t-1)d++;F[d].push(s);}
 const rot=s=>((s&63)<<1)|((s>>6)&1)|(((s>>7)&63)<<8)|(((s>>13)&1)<<7)|(s&16384),I=F.map(a=>new Map(a.map((s,i)=>[s,i])));
 const modes=[];
 for(const e of E){const dim=[],dr=[];
  for(let d=0;d<F.length;d++){
   let X=[],Y=[];
   for(let s of F[d]){
    let x=0n,y=0n,k=s;
    for(let t=0;t<7;t++,k=rot(k))if(e>>t&1){x^=1n<<BigInt(I[d].get(k));if(d)for(let u=k;u;u&=u-1)y^=1n<<BigInt(I[d-1].get(k^(u&-u)));}
    X.push(x);Y.push(y);
   }
   dim.push(gr(X));dr.push(gr(Y));
  }
  modes.push(dim.map((v,i)=>v-dr[i]-(dr[i+1]||0)));
 }
 let rows=[];
 for(let d=1;d<F.length;d++){let x=modes.map((t,i)=>t[d]/(i===0?1:3));if(x.some(y=>y))rows.push([d-1,x]);}
 return rows;
}
const rows=boards.map(ranktable);
if(E.join()!=="127,23,105"||JSON.stringify(rows)!=="[[[3,[2,1,1]]],[[3,[1,0,0]]],[[3,[2,1,1]]],[[3,[2,1,1]]],[[1,[1,0,0]]],[[2,[2,1,1]],[3,[2,0,0]],[4,[1,0,0]]]]")throw Error("equivariant census");
console.log({E,rows});
```
