# Symmetric interlace for long switches, by ordered anchor dilation

[Euler's long-switch jump chart](https://github.com/eliottcassidy2000/abstract-structures/blob/b2dd52aa4bb1d66c2fc88dd0f7d4a5d6071799ab/cards/marked-ray-escape/chanpak-long-alternating-component-jump-matrix.md) keeps all switches of a long alternating component together but yields a generally nonsymmetric matrix. There is also a symmetric alternating chart: split each anchor into ordered copies so all transposition endpoints are disjoint. Keep the resulting chords grouped. This gives a fixed-parameter selector in the number of long components using [the marked Pfaffian decoder](https://github.com/eliottcassidy2000/math/blob/bb2d0b6d9f1779e97137bf907f3ea41327d65fbb/research/chanpak_transposition_interlace_pfaffian_packet_decoder_20261214.md).

## Ordered anchor dilation and exact first return

Start from a supplied Hamilton permutation P and τ=P^{-1}Q. For each nontrivial cycle τ=(a,b_1,…,b_(k−1)) replace the vertex a on the Hamilton circle by a chain of k−1 consecutive copies a_1,…,a_(k−1), retaining one copy of every other vertex. This gives a longer Hamilton circle P'. Introduce the k−1 *disjoint* transpositions (a_i,b_i) and mark them as **one block**. Different τ cycles give disjoint blocks. A size-two τ cycle needs no extra copy. The total enlarged order is at most 2n.

Use the first copy a_1 to represent each original anchor, and the only copy of each other original vertex. When an entire block is switched in the right composition P'τ', its first-return routing on original representatives is:

* enter a_1, then go to the original successor P(b_1);
* from b_i for i<k−1, go through a_(i+1), then to P(b_(i+1));
* from b_(k−1) go directly to the first copy of P(a).

These are exactly the corresponding edges in Pτ. If the block is not selected, the chain is simply traversed from a_1 to its end. In either case every extra anchor slot is on one route between original representatives; it cannot form a deleted cycle of its own. This proof works for every simultaneous union of selected blocks, even if the original τ cycles interleave on P.

Consequently the ordinary symmetric alternating chord-intersection matrix has the exact cycle formula **1+nullity** for every legal principal union of entire blocks, by [the transposition interlace identity](https://github.com/eliottcassidy2000/abstract-structures/blob/95d5746657b1fefdb3786524a9ce6f20d33795aa/cards/marked-ray-escape/chanpak-two-packet-transposition-interlace.md). The dilation is an algebraic representation; it is not a claim that the artificial arcs form another tournament closing matrix. The first-return witness on the original support is what is valid.

## FPT selector and why the block marking is essential

Let ell be the number of cycles of τ of length at least three. Enumerate their 2^ell two-packet choices. Each choice pins the colors of all chords in each long block. The singleton chords (the original two-row components) remain free. Use the joint Pfaffian with color allowances to test existence and extract the rest. For m=sum(k−1) chord variables the bound is O(2^ell m³) field operations after constructing the chord matrix, with one-sided error in existence and a deterministically checkable first-return witness on success. To bound false rejection for the existence question it suffices to bound the failure probability on one satisfying long-block assignment. The case of unrestricted ell is still unresolved by this algorithm.

Dropping the grouping is an actual false positive, not a cosmetic change. In the [nine-vertex positive-parity obstruction](https://github.com/eliottcassidy2000/math/blob/820bef21a0c4fac111a83cebd7594ff8a9ee27a2/research/chanpak_closing_packets_positive_parity_cut_counterexample_sharp_nine_20261214.md), one long cycle gives eight chords. The full block has nullity two, and no legal split works. If its chords are allowed separate colors, **60** subsets give both complementary matrices nonsingular. The chosen two chords starting with indices 0 and 1 already give one such false certificate. The lost information is exactly the common switch flag.

Archive transfers: the [wiggly Hamilton-frame study](https://github.com/eliottcassidy2000/math/blob/34d43035baeadfcf74d49e40bd5ea01085ee0697/04-computation/wiggly_intraclass_s293.py) motivated comparing all switches in one base circle; the [odd-prime square-sum subdivision](https://github.com/eliottcassidy2000/math/blob/3f9fcd8bcd5e3b0850881ac11f753aaee2b9db85/05-knowledge/results/induced_square_pair_extension_20261019/ODD_PRIME_ONE_SUBDIVISION.md) motivated replacing a seam by an ordered route while retaining only its original incidence; and the [Petersen spectral index](https://github.com/eliottcassidy2000/math/blob/af55324467427cd5af5e63291532302030a4794e/05-knowledge/hypotheses/INDEX.md) motivated checking which information belongs to the full matrix versus its marked blocks. These are design analogies; no claim about ordinary Chan–Pak, square-sum Hamiltonicity, or a prime-wall bound follows.

Replay checks the full first-return maps and cycle/nullity identities on 6,195 block choices across 1,600 exact permutation fixtures, and verifies the false-split count on the nine-vertex example.

```js
function Expand(P,tau){
 const n=P.length,seen=new Set,cs=[];
 for(let i=0;i<n;i++)if(!seen.has(i)){let a=[];for(let j=i;!seen.has(j);j=tau[j]){seen.add(j);a.push(j);}if(a.length>1)cs.push(a);}
 const length=Array(n).fill(1);for(const a of cs)length[a[0]]=a.length-1;
 let base=[],N=0;for(let i=0;i<n;i++){base[i]=N;N+=length[i];}
 const p=Array(N),group=[],ch=[];
 for(let i=0;i<n;i++)for(let j=0;j<length[i];j++)p[base[i]+j]=j+1===length[i]?base[P[i]]:base[i]+j+1;
 cs.forEach(([a,...v],g)=>v.forEach((q,i)=>{ch.push([base[a]+i,base[q]]);group.push(g);}));
 return {p,base,ch,cs,group};
}
function cycles(p){let n=0,S=new Set;for(let i=0;i<p.length;i++)if(!S.has(i)){n++;for(let j=i;!S.has(j);j=p[j])S.add(j);}return n;}
function chordMatrix(p,ch){
 const pos=[];let j=0;for(let i=0;i<p.length;i++){pos[j]=i;j=p[j];}
 const E=ch.map(([a,b])=>[pos[a],pos[b]].sort((x,y)=>x-y));
 return E.map(([a,b],i)=>E.map(([c,d],j)=>+(i!==j&&((a<c&&c<b)!==(a<d&&d<b)))));
}
function nullity(A){A=A.map(x=>x.slice());let n=A.length,r=0;
 for(let c=0;c<n;c++){let j=r;while(j<n&&!A[j][c])j++;if(j===n)continue;[A[j],A[r]]=[A[r],A[j]];for(let u=r+1;u<n;u++)if(A[u][c])for(let v=c;v<n;v++)A[u][v]^=A[r][v];r++;}
 return n-r;}
let seed=893;const rng=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>11)%m);
let checks=0,trials=0;
for(let k=0;k<1600;k++){
 const n=2+rng(14),v=Array.from({length:n},(_,i)=>i),P=v.map(i=>(i+1)%n),T=v.slice();
 for(let i=n-1;i>0;i--){const j=rng(i+1);[T[i],T[j]]=[T[j],T[i]];}
 const {p,ch,cs,base,group}=Expand(P,T),A=chordMatrix(p,ch),inv=new Map(base.map((v,i)=>[v,i]));
 for(let m=0;m<1<<cs.length;m++){
  let U=v.slice(),I=p.map((_,i)=>i);
  cs.forEach((c,g)=>{if(m>>g&1)c.forEach(j=>U[j]=T[j]);});
  ch.forEach(([a,b],i)=>{if(m>>group[i]&1)[I[a],I[b]]=[I[b],I[a]];});
  const f=I.map(j=>p[j]),h=U.map(j=>P[j]);
  for(let i=0;i<n;i++){let j=f[base[i]],z=0;while(!inv.has(j)&&z++<p.length)j=f[j];if(inv.get(j)!==h[i])throw Error("first return");}
  const J=group.map((g,i)=>m>>g&1?i:-1).filter(i=>i>=0);
  if(cycles(f)!==cycles(h)||cycles(h)!==1+nullity(J.map(i=>J.map(j=>A[i][j]))))throw Error("nullity");
  checks++;
 }trials++;
}
const n=9,P=Array.from({length:n},(_,i)=>(i+1)%n),T=P.map((_,i)=>(i+2)%n);
const q=Expand(P,T),A=chordMatrix(q.p,q.ch),V=A.map((_,i)=>i);
let good=0,first=null;
for(let s=0;s<1<<V.length;s++){
 const i=V.filter(x=>s>>x&1),j=V.filter(x=>!(s>>x&1));
 if(nullity(i.map(x=>i.map(y=>A[x][y])))===0&&nullity(j.map(x=>j.map(y=>A[x][y])))===0){good++;first??=i;}
}
if(trials!==1600||checks!==6195||good!==60||nullity(A)!==2)throw Error('census');console.log({trials,checks,nine:{block:A.length,nul:nullity(A),falseSplitCount:good,first}});
```
