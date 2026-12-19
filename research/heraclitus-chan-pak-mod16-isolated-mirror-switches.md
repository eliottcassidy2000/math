# Isolating the hidden mod-16 effects of a mirror switch

This answers the local check suggested by [Erdős's mod-16 packing rule](https://github.com/eliottcassidy2000/math/blob/aec02b630562cb19306f70a9ccac982aa01414ef/research/erdos-chan-pak-mirror-cycle-orbits-mod-sixteen.md), building on [Littlewood's mod-8 rule](https://github.com/eliottcassidy2000/math/blob/8fe2d468be1aad052b2daef35bb4bfd5fb6dd0cc/research/littlewood-chan-pak-full-count-mod-eight-intersecting-mirror-cycles.md). The new calculation preserves the **integer counts** F and I, rather than just fixing the lower residue.

Let α be an involutive reversing symmetry of a tournament. As in the [Grinberg–Stanley expansion](https://arxiv.org/html/2307.05569#S7), use directed odd cycles of length at least three, with cyclic rotations identified. Let F count individually fixed cycles, I the distinct mate pairs that intersect, and D the distinct mate pairs that are disjoint. Define:

- C: over unordered pairs of distinct two-cycle mirror orbits, test whether a representative of the first is disjoint from **exactly one** member of the second. Count successful tests. This does not depend on which representative was chosen.
- L: count a fixed cycle and an intersecting two-cycle mirror orbit when the fixed cycle is disjoint from both members.

Then

    H ≡ 1 + 2F + 4I + 8(D+C+L)  (mod 16).

To derive it from the packing rule, split the moving disjoint two-cycle packing orbits by whether either contains a fixed cycle. In the neither-fixed case, distinct mate orbits contribute one moving packing orbit per disjointness type. Their parity is C, since there can be two types. In the one-fixed case, the fixed cycle is disjoint from both mates or neither. When both mates are also disjoint from each other, that term cancels against the invariant triple containing both mates and the fixed cycle. The remaining contribution is precisely L. Two fixed cycles are never disjoint: each contains the unique middle vertex. This separates cross-orbit compatibility from the interaction with the middle, rather than bundling them into two packing totals.

## Smallest-order witnesses holding F and I exactly fixed

Use labels 0,…,6, mirror i↦i XOR 1 on 0,…,5 and a fixed middle at 6. The masks below use the standalone replay's edge-order convention and produce **strong** tournaments on both sides. All retain the owner tournament.

| Change | Masks | (F,I) | Mod-16 term isolated | Full counts |
|---|---|---|---|---|
| Flip both arcs linking the middle to pair (2,3) | 4→516 | (6,10) | C | 85→77 |
| Flip both arcs linking the middle to pair (2,3) | 69→581 | (8,16) | L | 137→129 |
| Reverse the four arcs between pairs (0,1) and (2,3), changing the preferred sign without changing its owner | 17→23 | (7,9) | C | 67→75 |

The first two examples are especially useful together: the identical kind of middle flip changes the cross-orbit term in one board and the middle interaction term in another. For these edge moves, order seven is sharp for such a change with F and I fixed: the complete census through order six finds none. On seven vertices there are 48 labelled middle flips isolating C, 48 isolating L, and 96 cross-block sign flips isolating C. The sharp cutoff for a single internal mirror-pair arc flip is **eight vertices**: masks 166→167 give full counts 285→325 at (F,I)=(0,45). Here D=4 and L=0 stay fixed, while C toggles. The eight-vertex census finds exactly 1,536 such labelled internal flips, all isolating C; no internal flip through seven vertices worked. No extrapolation is asserted.

The replay enumerates every compatible labelled tournament through seven vertices, and every compatible eight-vertex tournament for internal seam flips only. It records each undirected switch edge once. Each witness type is also checked by a direct Hamiltonian-path DP.

```js
const half=(n)=>Math.floor(n/2);
const alpha=(n,i)=>i===2*half(n)?i:i^1;
const canon=L=>{const t=L.indexOf(Math.min(...L));return L.slice(t).concat(L.slice(0,t)).join(",");};
function build(n,s){
 let A=Array(n).fill(0),bits=0,seam=[],middle=[],cross=[];
 const edge=(i,j)=>{A[i]|=1<<j;A[alpha(n,j)]|=1<<alpha(n,i);};
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!(((A[i]>>j)|(A[j]>>i))&1)){
  if((i^1)===j)seam.push(bits);else if(n%2&&j===n-1)middle.push(bits);else if(j%2===0)cross.push(bits);
  (s>>bits&1)?edge(i,j):edge(j,i);bits++;
 }return [A,[seam.map(e=>1<<e),middle.map(e=>1<<e),cross.map(e=>3<<e)]];
}
function obs(A){
 const n=A.length,C=[],F=[];
 const mask=L=>L.reduce((s,i)=>s|1<<i,0);
 function walk(P,s){
  const i=P[0],j=P.at(-1);
  if(P.length>=3&&P.length%2&&A[j]>>i&1){
    let x=P.join(","),q=[...P].reverse().map(i=>alpha(n,i)),y=canon(q);
    if(x===y)F.push(s);else if(x<y)C.push([s,mask(q)]);
  }
  for(let k=i+1;k<n;k++)if(!(s>>k&1)&&A[j]>>k&1)walk([...P,k],s|1<<k);
 }
 for(let i=0;i<n;i++)walk([i],1<<i);
 let d=0,c=0,l=0,I=0;
 for(let i=0;i<C.length;i++){
   const [a,b]=C[i];
   if(a&b){I++;for(const f of F)l^=Number(!(f&(a|b)));}else d++;
   for(let j=0;j<i;j++)c^=Number(!(a&C[j][0]))^Number(!(a&C[j][1]));
 }
 return [F.length,I,d,c,l];
}
function hp(A){
 const n=A.length,T=(1<<n)-1,D=new Uint32Array((T+1)*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<=T;s++)for(let i=0;i<n;i++)if(D[s*n+i])
 for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)D[(s|(1<<j))*n+j]+=D[s*n+i];
 return D.slice(-n).reduce((x,y)=>x+y,0);
}
for(let n=2;n<=8;n++){
 let m=half(n),N=1<<(m*m+(n%2)*m);
 let [_,edges]=build(n,0), all=Array.from({length:N},(_,s)=>obs(build(n,s)[0]));
 for(let type=0;type<(n===8?1:3);type++){let classes={}, examples={}, count=0;
 for(let s=0;s<N;s++)for(let e of edges[type])if(s<(s^e)){
   let q=s^e,a=all[s],b=all[q];
   if(a[0]!==b[0]||a[1]!==b[1])continue;
   let variant=a.slice(2).reduce((z,x,i)=>z+(((x^b[i+2])&1)<<i),0);
   classes[variant]=(classes[variant]||0)+1;
   if([1,2,4,7].includes(variant)){
     count++;if(!examples[variant]){
      let H=hp(build(n,s)[0]),J=hp(build(n,q)[0]);
      if((H-J)%16===0||(H-J)%8!==0)throw Error("seam");
      examples[variant]=[s,q,a,b,H,J];
     }
   }
 }
 console.log({n,type,count,classes,examples});}
}
```
