# Every Rule 30 period doubling is followed by a unique reverse step

[Fermat's finite-state certificate](https://github.com/eliottcassidy2000/math/blob/a34202c330d355e669505a7e1ff48b93c2645f17/05-knowledge/results/fermat_rule30_ring_period_double_cover_collision_bijection_20261212.md) rules out consecutive backward period doublings. There is a stronger local mechanism: **each doubled predecessor has a synchronizing monodromy, and hence exactly one predecessor on its new width or any further cover**. The two ordered tracks identify literal $010$ substrings, any one of which synchronizes. They also specify all of the doubled predecessor's one-run lengths.

## The run read in the doubled predecessor

Use the backward quotient states $A=00,B=01,C=\{10,11\}$, with letter maps $T_0=(A,C,C)$ and $T_1=(C,A,B)$. The output bit of a predecessor at a visited state is 1 exactly in state $C$. The unordered pair graph for an orphan's swapped return has a loop at $AC$, and all other activity lies in the triangles
\[
 AC\xrightarrow{1}BC\xrightarrow{1}AB\xrightarrow{0\ {\rm or}\ 1}AC.
\]
This is the same pair graph used in [the marked lift counts](./gauss_rule30_period_two_lift_weight_distance_parity_20261212.md). A swap must visit $AB$ at least once: the only returning pair path avoiding it consists entirely of $AC$ loops, and each of those loops preserves the order.

Suppose there are $j$ triangle atoms, and let $\ell_i$ be the number of consecutive $AC$ loops just before the $i$th triangle departs $AC$. On those $\ell_i+1$ consecutive $AC$ sites, one track emits a run of ones (loops preserve the $C$ track). Before this stretch both tracks emit zero at $AB$. The departure $AC\to BC$ switches which track is in $C$, so the run is terminated by a zero on its own track. On the *other* track, that $BC$ visit is a literal isolated 1: it is preceded by a zero at the last $AC$ and followed by a zero at $AB$. These are all the ones emitted by the two tracks. Since the tracks exchange on return they are the two successive halves of the **same** width-$2w$ predecessor. Its exact cyclic one-run multiset is therefore
\[
 \{\ \underbrace{1,\ldots,1}_{j\ {\rm times}},\
              \ell_1+1,\ldots,\ell_j+1\ \}.
\]
In particular it has at least $j$ isolated ones and exactly $2j$ one runs. Here $j=w-d$ if $d$ is the agreement-complement distance of the two halves. Reading backward reverses the cyclic order but does not change these run statements.

## Why the next inverse fiber is a singleton

The letter sequence $010$ synchronizes the decoder: $T_0$ has image $AC$, then $T_1$ sends it to $BC$, and the second $T_0$ merges it to $C$. Reversal of that substring is the same substring. Thus a single isolated 1 in the desired output makes the full ring monodromy constant after cutting before it; cyclically moving the cut preserves the periodic states. A constant map has one fixed state and no longer cycles, and the reduced state has a unique literal lift around the ring. This proves the singleton assertion on every cover (the sole periodic state remains fixed under all iterates). If the doubled predecessor has least period $2w$, so does its unique predecessor, since applying Rule 30 cannot increase least period.

The local mechanism thus re-proves the no-consecutive-doubling bound without searching a transformation-product graph, and excludes branching at the immediately following reverse step. It says nothing about later branching or the infinite single-seed orbit.

## Literal replay

Enumerate doubled predecessors through base width 9, check the literal inverse image count of each, and compare its full run multiset to the pair atoms.

```js
const T=[[0,2,2],[2,0,1]],chk=x=>{if(!x)throw Error("check")};
function F(x,w){
 const m=(1<<w)-1;
 return ((x<<1|x>>(w-1))^(x|(x>>1|((x&1)<<(w-1)))))&m;
}
let checked=0;
for(let w=3;w<=9;w++){
 const N=1<<(2*w),M=(1<<w)-1,C=new Uint8Array(N);
 for(let x=0;x<N;x++)C[F(x,2*w)]++;
 for(let x=0;x<N;x++){
  const y=F(x,2*w);
  if((y&M)!==(y>>w)||(x&M)===(x>>w))continue;
  checked++;chk(C[x]===1);
  const g=[0,1,2];
  for(let i=w-1;i>=0;i--)for(let k=0;k<3;k++)g[k]=T[y>>i&1][g[k]];
  let a=g.findIndex((q,i)=>q!==i&&g[q]===i),b=g[a];
  chk(a>=0);const pairs=[];
  for(let i=w-1;i>=0;i--){
   pairs.push([a,b].sort().join(""));
   const t=T[y>>i&1];a=t[a];b=t[b];
  }
  const predict=[];
  for(let i=0;i<w;i++){
   if(pairs[i]==="12")predict.push(1);
   if(pairs[i]==="02"&&pairs[(i+w-1)%w]!=="02"){
    let j=1;while(pairs[(i+j)%w]==="02")j++;
    predict.push(j);
   }
  }
  const runs=[],n=2*w,bits=i=>x>>((i+n)%n)&1;
  for(let i=0;i<n;i++)if(bits(i)&&!bits(i-1)){
   let j=1;while(bits(i+j))j++;runs.push(j);
  }
  const ord=(a,b)=>a-b;chk(String(runs.sort(ord))===String(predict.sort(ord)));
 }
}
chk(checked===268);
```
