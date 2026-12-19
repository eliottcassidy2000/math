# Eleven adaptive raw source reads correct one error

The [optimal 30-tap fixed bank](https://github.com/eliottcassidy2000/math/blob/e4a195260120776e7ed0394a4e6268df72aa974f/research/gilbreath-cap-twelve-exact-thirty-raw-source-reads.md) handles 32 extremal cap-twelve shapes with an unknown starting residue phase. Allow adaptive choice of each previously unread position. Then **11 reads suffice**, and at least **10** are needed if the output must identify both shape and phase. The shape-only lower bound is not claimed.

Use the 64 hypotheses (32 normalized words and their complements). At each node keep two disjoint sets: $A$ consistent with all answers and $B$ consistent after exactly one wrong answer. With a bit-one mask $M$ and complementary mask $N$, the children are
$$
(A\cap M,\;(B\cap M)\cup(A\cap N)),\qquad
(A\cap N,\;(B\cap N)\cup(A\cap M)).
$$
Choose the unused position minimizing ten times the larger child score plus the smaller, where score is $4|A|+|B|$. Break ties by least position. Stop if at most one hypothesis remains. The replay below explores *every* possible answer path and verifies its depth is at most 11. This is a constructive upper bound, not an optimality proof for 11.

A worst-case depth $h$ tree can be padded to depth $h$ with unused queries (the relevant lower bound has $h<10$). Each hypothesis generates exactly $h+1$ distinct transcripts: no error, or an error at one designated time. The positions queried after an error can change, but distinct error times still give distinct transcripts by looking at the first differing answer. All sets of transcripts must be disjoint if both shape and phase are returned. Hence $64(h+1)\le2^h$, which fails for $h\le9$.

## Replay

Here A is the final map of the [cap-twelve wheel census](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md).

~~~js
const W=[...A.values()];
if(W.length!==32)throw Error("expected 32 shapes");
const M=Array.from({length:165},(_,j)=>W.reduce((s,w,i)=>
  s|(BigInt(w[j]>>1&1)<<BigInt(i))|(BigInt(1^(w[j]>>1&1))<<BigInt(i+32)),0n));
const all=(1n<<64n)-1n;
function pc(x){let k=0;for(;x;x&=x-1n)k++;return k;}
let max=0, leaves=0;
function visit(a,b,used,t){
  if(pc(a|b)<=1){if(a|b)leaves++;max=Math.max(max,t);return;}
  if(t===11)throw Error("depth exceeded");
  let j=-1,score=Infinity;
  for(let i=0;i<M.length;i++)if(!((used>>BigInt(i))&1n)){
    const m=M[i],n=all^m;
    const x=4*pc(a&m)+pc((b&m)|(a&n));
    const y=4*pc(a&n)+pc((b&n)|(a&m));
    const s=10*Math.max(x,y)+Math.min(x,y);
    if(s<score){score=s;j=i;}
  }
  const m=M[j],n=all^m,U=used|(1n<<BigInt(j));
  visit(a&m,(b&m)|(a&n),U,t+1);
  visit(a&n,(b&n)|(a&m),U,t+1);
}
visit(all,0n,0n,0);
if(max!==11||leaves!==636)throw Error([max,leaves]);
~~~

This is a finite adaptive coding result for admissible prime patterns, not a theorem about arbitrary prime windows or a Rule 30 prize.
