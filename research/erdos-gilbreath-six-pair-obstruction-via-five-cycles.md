# Replacing the adaptive pair search by twelve five-cycles

[Euler's full decision replay](https://github.com/eliottcassidy2000/math/blob/1daa7d9cf3a75946e19fdb458b0665843b8cbb4a/research/euler-pascal-six-attempts-need-a-three-coordinate-pool.md) excludes six adaptive distinct singleton/pair reads against one lie. Here is a much smaller obstruction: any candidate is forced onto **one five-site set**, with just **twelve unordered opening banks**. Each is already stuck after a wrong fifth answer. Thus there is no need to search early disagreement branches. This works on the original lower-triangular Pascal clock.

By [Weil's honest-prefix argument](https://github.com/eliottcassidy2000/math/blob/3b6ffa074c9f0532e8987cc58701fa8746857cf2/research/weil-gilbreath-disjoint-window-even-code-obstruction.md), the first five queries on the all-agree branch separate every bad tape at distance at least two, and on the marked directions form the even-weight [5,4,2] code. An outsider of odd column weight would force every marked singleton functional to appear among the five. But singleton c (toggle 4) is not expressible by any pair: the raw marked types are 0, a, b, u=a+b+c, v=a+b+c+d, and the sum of at most two types cannot equal c. Thus all outsiders have even columns. The five physical masks sum to zero, using invertibility of the Pascal map.

Treat each pair as an edge and each singleton as an edge to a formal zero vertex. The mask sum condition means every vertex has even degree (including the zero vertex). No proper nonempty subfamily can sum to zero since the restriction to the four marks has only the full-bank relation. Consequently the five edges are a simple five-cycle. Its rank on the marked coordinates is the affine rank of its vertex types, so it uses each of the five types exactly once. The type multiplicities including the formal vertex are 4,3,3,2,1; on each set of five representatives there are 12 unordered cycles. This is the usual graphic circuit relation applied to physical reads rather than to interval endpoints.

Of the 864 cycles, only 12 achieve distance two from all 299 bad words. All 12 use the raw sites {1,2,3,4,12} and none uses the formal vertex. For each possible last edge, flip the fifth response and keep the preceding four matching. Every bad word at distance two whose truth disagrees on that edge can match exactly this prefix with one lie. Its truthful sixth response must therefore disagree, since the good word has used its single lie and must be accepted if the sixth answer agrees. Across all 60 cycle/last-edge choices the only singleton or pair that disagrees on all such bad words is the last edge itself. This rules out any fresh last repair. Five honest-prefix checks are needed even if early stopping is allowed: fewer than five cannot realize a dimension-four code of distance two.

```js
const W=x=>x?1+W(x&(x-1)):0;
const P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){y^=(x>>j&1)<<i;if(!j)break;}return y};
const B=Array.from({length:4096},(_,i)=>i).filter(x=>W(x)<4).map(w=>P(w^2062));
const types=[[-1,0,4,8],[1,5,9],[2,6,10],[3,7],[11]];
const Q=Array.from({length:4095},(_,i)=>i+1).filter(i=>W(i)<=2);
const per=a=>a.length?a.flatMap((x,i)=>per(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]];
const orders=per([1,2,3,4]).filter(p=>p[0]<p[3]);
let cycles=0,pass=0,rep=0,sites=new Set;
for(let a of types[0])for(let b of types[1])for(let c of types[2])for(let d of types[3])for(let ord of orders){
  const v=[a,b,c,d,11],s=[0,...ord].map(i=>v[i]<0?0:1<<v[i]);
  const q=s.map((x,i)=>x^s[(i+1)%5]);
  const D=B.map(x=>q.reduce((z,y,i)=>z|((W(x&y)&1)<<i),0));
  cycles++;
  if(D.some(x=>W(x)<2))continue;
  pass++;sites.add(v.join());
  for(let i=0;i<5;i++){
    const R=B.filter((x,j)=>D[j]>>i&1&&W(D[j])===2);
    if(!R.length)throw Error("missing ambiguity");
    rep+=Q.filter(y=>y!==q[i]&&R.every(x=>W(x&y)&1)).length;
  }
}
if(cycles!==864||pass!==12||rep!==0||[...sites].join()!=="0,1,2,3,11")
  throw Error([cycles,pass,rep,[...sites]]);

```

The result is a finite observation obstruction; it does not decide which of the rival words occur on consecutive prime gaps.
