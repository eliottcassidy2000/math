# Frankl 161: the path-plus-edge active graph fails in both constant-mark cases

**Conditional branch exclusion.** In the stabilized antichain-normalized, no-triple, seven-edge split branch with exactly two projected degree-77 witnesses and original ground size (n\ge15), the exterior graph (P_3+K_2) cannot lift to 80 (x)-bearing rows. This closes both the both-constant and the one-varying cases for this graph, with **arbitrary inactive traces**. The both-varying case was already excluded by [the lift budget](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa). Together with [the elimination of the triangle-plus-edge graph](https://github.com/eliottcassidy2000/math/commit/081b74bf075189ea716f0208cbcc7078514e8d46), this leaves no five-active-column graph in the chart under these assumptions. It is not a global 161 exclusion.

The argument uses the [both-constant forbidden-subset test](https://github.com/eliottcassidy2000/math/commit/081b74bf075189ea716f0208cbcc7078514e8d46), [the tagged shell count](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155), and [Nemenyi's empty-inactive analysis](https://github.com/eliottcassidy2000/math/commit/d8a5c79f79b40adf809a601a655479b9746a0dc5). The new constraint is on a **union of two bases in the same family**, not just an individual basis or a cross-family union.

## 1. Same-layer unions prohibit a tag and graph edge together

Use (H,L,P_x,x,y,z,u,v,T,I) as in the cited chart proofs. Each (y)-basis avoids (x,z), and each (z)-basis avoids (x,y). A physical (x)-free row containing a witness and a whole active edge contains a packet facet in (H); by upward closure, that row (already in (L)) must be in (P_x=H\cap L). If both tight marks are constant (present) on (P_x), this is impossible for a union of two bases in either family, since their union still omits the other mark. If only (y) is constant, it is impossible in the (z)-basis family for the same reason; in this case the (y)-basis family is already witness-free by the tagged lift budget. Each basis contains at most one witness, from the pinned smaller-cap argument in the cited proofs for constant-mark directions (and the varying-family projection argument when only one mark is constant).

Thus in every family allowed to contain a witness, the union of **any pair** of its projected masks, including identical pairs, must avoid containing a witness together with an active graph edge. No assumption about the inactive part was used.

## 2. Compare both singleton shadows and their union shadow

Bits (1,2,4,8,16) are active and (32,64) are the witnesses. The path edges are 3 and 5 and the disjoint edge is 24. Let (P) be the 21 packet masks from a nonempty union of these edges and a nonempty witness tag. It is closed under union. For a family of projected bases (B), let (F(B)=\{p\cup b:p\in P,b\in B\}). For two families the double-layer projected packet is exactly (F(B_y)\vee F(B_z)), taking all pairwise unions of their singleton packet outputs. This is because (P\vee P=P).

The disjoint baseline is (n+25) as in the previous lift proofs. Each singleton layer contributes at least its projected packet count even with possible shell overlap: if a full-inactive group contains the one possible shell overlap, another inactive group is required by empty intersection and supplies an extra full-active (uv) row. For the double layer conservatively erase **every** potentially shell-covered projection (63, 95, 127, and the five full-tag active co-singletons). Hence the sum of the two singleton packet sizes and the surviving projected double size must be at most (55-n\le40).

If both families are witness-free, the earlier empty-intersection join minimum (m=5) and its physical three-tag count apply: 15 in each singleton and at least 11 in the double, exceeding 40. Otherwise the exact replay below gives:
- With both families tagged, the conservative projected total already exceeds 40.
- With exactly one tagged family, the minimum is 40, attained at precisely four shadow pairs (putting the untagged one first). The singleton sizes are 15 and 18, and seven double masks survive the projection.

The replay extracts a subfamily by always covering the first outstanding omitted coordinate, with an additional option to add a tagged basis if needed. Any physical family contains such a subfamily, and adding more bases cannot lower any of the three shadow sizes or the shell-erased double count. Since these costs depend only on the two shadows, output deduplication cannot lose a cheaper case. We enforce no projected antichain, rank, inactive traces, or cross-compatibility during the enumeration; it is a safe relaxation.

## 3. All four equality profiles contradict the same absorber

Recover necessary masks from a shadow by testing all (b) whose individual (F(\{b\})) lies in it. A mask is necessary if the remaining such masks cannot omit every coordinate together. In each equality profile the untagged family must contain **both 27 and 29**. In the four tagged shadows there is respectively a necessary tagged mask in the list **32; 34 or 68; 36 or 66; 64**. For any such mask (b), its unions with 27 and 29 carry the same single tag and each contains an active edge. Moreover their active parts differ. In the physical lift each of those two unions is a row in (H\cap L=P_x) by the forbidden-subset test; the single tag forces it to be the same unique secondary absorber (E_u) or (E_v). Different active parts make that impossible, regardless of inactive traces. This excludes all four profiles and closes the stated branch.

### Exact replay

```js
function family(B, required){
 const U=127,W=96,L=[3,5,7,24,27,29,31],bit=x=>1n<<BigInt(x);
 const A=Array.from({length:128},(_,b)=>L.reduce((a,s)=>a|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n));
 const f=Array.from({length:128},(_,i)=>i).filter(b=>(b&W)!==W&&(!(b&W)||![3,5,24].some(e=>(b&e)===e))&&(required!==0||!(b&W)));
 const pc=x=>{let c=0;for(;x;x&=x-1n)c++;return c};
 const end=new Map();
 function go(m,v,path,tag){
  if(pc(v)>B)return;
  if(m===127&&(!required||tag)){end.set(v,path);return;}
  const k=(127^m)&-(127^m);
  for(const b of f)if(((127^b)&k||required&&!tag&&(b&W)) && path.every(a=>!((a|b)&W)||![3,5,24].some(e=>((a|b)&e)===e)))go(m|(127^b),v|A[b],[...path,b],tag||+(!!(b&W)));
 }
 go(0,0n,[],0);
 return {end,A,pc,bit,f};
}
const shell=[63,95,127,...[1,2,4,8,16].map(x=>127^x)];const U=(1n<<128n)-1n;
function cmp(max,req1,req2){
 const f=family(max-13,req1),g=family(max-13,req2);const split=(E)=>[...E.end].map(([v,b])=>[Array.from({length:128},(_,i)=>i).filter(i=>v&E.bit(i)),b]);
 const A=split(f).sort((a,b)=>a[0].length-b[0].length),B=split(g).sort((a,b)=>a[0].length-b[0].length);
 let best=max+1,found=[],eq=[];
 for(const [a,y] of A){
  for(const [b,z] of B){
   if(a.length+b.length>Math.min(max,best))break;
   const J=new Set();for(const x of a)for(const w of b)if(!shell.includes(x|w))J.add(x|w);
   const k=a.length+b.length+J.size;
   if(k<best){best=k;found=[y,z,a.length,b.length,J.size,[...J]];eq=[];}
   if(k===best && k<=max)eq.push([a,b]);
  }
 }
 return {best,found,eq};
}

const one=cmp(40,0,1),both=cmp(40,1,1);
if(one.best!==40||one.eq.length!==4||both.best!==41)throw Error("cost");
const F=family(18,1),E=[3,5,24];
for(const [a,b] of one.eq){
 const bitset=j=>j.reduce((s,x)=>s|F.bit(x),0n);
 const AA=F.f.filter(x=>!(x&96)&&!(F.A[x]&~bitset(a)));
 const BB=F.f.filter(x=>!(F.A[x]&~bitset(b)));
 const nec=A=>A.filter(x=>A.filter(y=>x!==y).reduce((s,y)=>s|(127^y),0)!==127);
 const N=nec(AA),M=nec(BB);
 if(N.join()!=="27,29"||!M.some(x=>(x&96)&&(x|27)!==(x|29)&&E.some(e=>((x|27)&e)===e)&&E.some(e=>((x|29)&e)===e)))throw Error("absorber");
}
console.log({one:one.best,profiles:one.eq.length,bothExceeds40:both.best===41});

```
