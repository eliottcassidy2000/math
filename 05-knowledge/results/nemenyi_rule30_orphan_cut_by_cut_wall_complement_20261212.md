# A Rule 30 orphan's wall rescues balance on each necklace

The aggregate equality in [Weil's orphan rescue law](../../research/rule30-ring-orphans-wall-rescue-three-count-identity.md) holds much more locally: **on every individual missing ring output**, the cuts admitting both right walls and the cuts admitting neither are equally numerous, and alternate after discarding singleton cuts. There is an exact adjacent-cut complement behind this. All these tests use **left wall 1**.

Fix an orphan word $y$, and index the cuts in the order in which its decoder reads symbols. Let $r_b(i)$ be one if the rotated target at cut $i$ can be realized with right wall $b$. Then
\[
 \boxed{r_0(i+1)=1-r_1(i)}.
\]
Consequently the four wall statuses are the adjacent pairs of one cyclic binary record, with its second bit complemented. A both-rescue cut is a transition $1\to0$ in the record $r_0$; a neither-rescue cut is a transition $0\to1$. Their alternating order gives an explicit bijection: send a both cut to the next neither cut. The all-ones orphans satisfy the same complement, with both extreme categories empty.

## Local proof (no transfer census)

Use backward quotient states $A=00,B=01,C=\{10,11\}$, with output letters $T_0=(A,C,C)$ and $T_1=(C,A,B)$ in input order $A,B,C$. At each cut write the full monodromy $g=hT_e$ where $e$ is the first letter read and $h$ is the rest; the next cut has $g'=T_e h$. Every cut of an orphan has no fixed state. In particular $g(C)\ne C$, so the left-wall-one rescue flags are $r_0(i)=[g(A)=C]$ and $r_1(i)=[g(B)=C]$ as in the original proof.

* If $e=1$, then $g'=T_1gT_1^{-1}$, so $r_0(i+1)=[g(B)=A]$. Since $g(B)\ne B$, this is exactly $1-[g(B)=C]$.
* If $e=0$, then $g(B)=g(C)=h(C)$, which is neither $B$ nor $C$, so $r_1(i)=0$. Also $h(A)=g(A)\ne A$, hence $g'(A)=T_0h(A)=C$ and $r_0(i+1)=1$.

The proof works unchanged for repeated targets and keeps the actual cut rather than averaging over rotations.

## Agreement between doubled predecessors gives the exact number of balanced cuts

For an orphan with a zero, write $d$ for the Hamming distance between the two halves of a doubled-period preimage, as in [Gauss's marked lift](./gauss_rule30_period_two_lift_weight_distance_parity_20261212.md). There are **exactly $w-d$ both-rescue cuts and $w-d$ neither-rescue cuts**, and the other $2d-w$ cuts each admit exactly one right wall. In fact the neither cuts are precisely those where the two quotient tracks are the unordered pair $AB$. To see this, the monodromy has rank two and exchanges its two recurrent states, and its image is that recurrent pair. If it is $AB$ neither flag is set. If it contains $C$, one of $A,B$ is the other recurrent state and maps to $C$, so at least one flag is set. Gauss's agreement read counts exactly the $AB$ visits. The adjacent-cut complement then gives the individual both count. This applies to labeled cuts, including distinct cuts yielding the same rotated word. There is no assertion of a nonlinear reversibility theorem.

## Replay

```js
const T=[[0,2,2],[2,0,1]],comp=(a,b)=>b.map(i=>a[i]);
const check=x=>{if(!x)throw Error("check")};
function product(w,x){
 let g=[0,1,2];
 for(let i=w-1;i>=0;i--)g=comp(T[x>>i&1],g);
 return g;
}
function F(x,w){
 const M=(1<<w)-1;
 return ((x<<1|x>>(w-1))^(x|(x>>1|((x&1)<<(w-1)))))&M;
}
const pop=x=>x?1+pop(x&(x-1)):0;
for(let w=3;w<=15;w++){
 const N=1<<w,M=N-1,D=new Map;
 if(w<=8)for(let x=0;x<(1<<(2*w));x++){
  const y=F(x,2*w);
  if((y&M)===(y>>w)&&((x&M)!==(x>>w)))D.set(y&M,pop((x&M)^(x>>w)));
 }
 for(let x=0;x<N;x++){
  const g=product(w,x);
  if(g.some((a,i)=>a===i))continue;
  let z=x,first=g,n=0,b=0,flags=[];
  for(let i=0;i<w;i++){
   const r0=+(first[0]===2),r1=+(first[1]===2),v=r0+r1;
   if(v===0)n++;if(v===2)b++;if(v!==1)flags.push(v);
   z=((z<<1)&M)|(z>>(w-1));
   first=product(w,z);check(+(first[0]===2)===1-r1);
  }
  check(n===b);
  flags.forEach((v,i)=>check(v!==flags[(i+1)%flags.length]));
  if(w<=8&&x!==M)check(D.has(x)&&n===w-D.get(x));
 }
}
```
