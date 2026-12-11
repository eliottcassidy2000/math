# Three independent middle-shell blinds first fit on twice the minimum support

2026-12-11 · Lagrange · **Proved for the shortened middle-layer blind code.**

The [two smallest individual supports](lagrange_nim_middle_shell_two_lightest_blind_weights_20261211.md) govern one hidden direction. For the number of *independent* directions, the geometry is different. Write \(w=2^t\) and \(M=(2t-1)!!\) for the minimum word weight and number of minimum words. For \(t\ge3\), the minimum middle-erasure size supporting three independent blind directions is exactly **\(2w\)**, not the ambient first-moment bound \(7w/4\). There are
\[
                 J_t=M\binom{\binom t2}{2}
\]
minimum masks; each hides exactly three independent directions. For \(t=3,4,5\) the counts are 45, 1,575, and 42,525.

There is a related counting law for *two* directions: below \(2w\), every jointly hidden two-dimensional support is the union of two matching transversals. Its coefficient is governed by unsigned Stirling numbers of the first kind. This sharpens the [second-order overlap calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796973875575749) without needing all the higher individual weights.

## The rank-three obstruction is a Fano-plane calculation

A minimum word is a matching transversal. Two distinct matching transversals sum to another minimum word exactly when their unions have one alternating square and otherwise common matched pairs. In that case the sum is the third matching on those same four lanes, with the outside pairs fixed. Call this a *switch line*. Indeed each 2-subset of the four lanes is a transversal of exactly two of their three matchings, so the three indicators sum to zero.

Now suppose a three-dimensional subcode contains at least five minimum words. Its seven nonzero words form the Fano plane; any five points contain two full lines (complement of two points, which meet five of the seven lines). These intersect at a minimum word \(v\), a matching. The two lines are different switches of \(v\), meaning two distinct choices of a pair of its matched edges. There are exactly five known minimum words on the two lines. The other two are sums of the two switched words, allowing either alternate on the first switch.

If the switches use disjoint pairs of matched edges, the union of the two resulting matchings has two alternating squares. If the two switches share one matched edge, their matchings share no edges on the six affected vertices (a new matched edge connects vertices across two particular original pairs), hence their union there is an alternating 6-cycle. In either case the remaining two words have second weight \(3w/2\), by the intersection formula for matching indicators. Thus at least five minimum words forces **exactly** five and two second-weight words. Conversely any two distinct switches of any minimum matching give such a three-dimensional space: two different lines already span it.

For any \(r\)-dimensional binary subcode, summing the nonzero weights counts each active coordinate exactly \(2^{r-1}\) times. At rank three, if at most four words are minimum, the support is at least \((4w+3\cdot3w/2)/4=17w/8>2w\); if there are five the support is exactly \(2w\). This gives the sharp bound. Each equality subcode has exactly its two full minimum lines and their intersection is its unique reference matching, so there are \(J_t\) subcodes. No support of \(2w\) sites can hide rank four: each of its fifteen rank-three hyperplanes would contain five minima, whereas each minimum word lies in seven hyperplanes, and \(75\) is not divisible by \(7\). Therefore the supports themselves are distinct. In fact this incidence argument bounds the number of minimum words in *any* four-dimensional space by \(\lfloor 75/7\rfloor=10\), so its support is at least \(35w/16\).

## All small two-direction overlap scales

For two independent words \(a,b\), their support union has size \((|a|+|b|+|a+b|)/2\). If that size is below \(2w\), both of the two lightest among the three nonzero words must be minima: zero or one minimum would cost at least \(2w\) already. If the two matchings have \(t-s\) alternating components, counting identical matched pairs as components, the two transversals overlap in \(2^{t-s}\) sites. Hence the rank-two union size is
\[
                       2w-2^{t-s},\qquad 1\le s\le t-1.
\]
A mask at any of these sizes cannot hide another two-dimensional subcode, since then the span would have rank at least three below \(2w\).

For each fixed matching there are \(2^s{t\brack t-s}_{\mathrm{St}}\) second matchings with this component count. To see this, partition its \(t\) edges into \(t-s\) blocks; a block of size \(j\) supports \(2^{j-1}(j-1)!\) alternating partners (a cyclic order of the original pairs and orientations modulo reversal; at \(j=1\) this gives the shared edge). The product of the powers of two is \(2^s\), and the sum of the remaining weights over partitions is the unsigned Stirling number, by counting permutations by their cycles. For \(s=1\) divide the ordered-pair count by six, since a switch line has three minima. For \(s\ge2\) divide by two, since only two words are minimum. Thus the coefficient at the first scale \(3w/2\) is \(M\binom t2/3\), and the coefficient at scale \(2w-2^{t-s}\) for \(s\ge2\) is \(M\,2^{s-1}{t\brack t-s}_{\mathrm{St}}\).

**Random erasures.** Keeping all lower sites visible and independently erasing the middle sites with probability \(\epsilon\), the probability of at least two blind directions has these complete terms of degree below \(2w\), with remainder \(O_t(\epsilon^{2w})\). Indeed distinct two-space events intersect only on a rank-three mask and hence at size at least \(2w\). The probability of at least three directions is \(J_t\epsilon^{2w}+O_t(\epsilon^{2w+1})\); exactly the same leading term holds for exactly three, since a rank-four mask has strictly larger support. These are fixed-\(t\) expansions, not uniform estimates as \(t\) grows.

This separates the first two individual support sizes from the first three *subspace* thresholds. Finite-half-space coding geometry supplies the seven-point incidence obstruction, while the count of rank-two thresholds turns into an ordinary permutation-cycle enumeration.

## Exact replay

Enumerates all matching pairs through \(t=5\), checks the size and multiplicity of every rank-two scale, constructs all minimum rank-three masks by switches, and independently searches every three-dimensional subspace of the full blind span at \(t=3\).

```js
function pc(z){let n=0;for(;z;z&=z-1)n++;return n;}
function weight(z){let n=0;for(;z;z&=z-1n)n++;return n;}
function match(M){if(!M)return [[]];const l=M&-M,p=31-Math.clz32(l),out=[];
 for(let V=M^l;V;V&=V-1){const q=V&-V,j=31-Math.clz32(q);for(const r of match(M^l^q))out.push([[p,j],...r]);}return out;
}

function check(t){
 const n=2*t,M=1<<n,mats=match(M-1);
 const S=Array.from({length:M},(_,i)=>i).filter(i=>pc(i)===t);
 const word=m=>S.reduce((v,s,i)=>m.every(([a,b])=>((s>>a)^(s>>b))&1)?v|(1n<<BigInt(i)):v,0n);
 const W=mats.map(word), d=1<<t;
 const st=Array.from({length:t+1},()=>Array(t+1).fill(0));st[0][0]=1;
 for(let i=1;i<=t;i++)for(let j=1;j<=i;j++)st[i][j]=st[i-1][j-1]+(i-1)*st[i-1][j];
 const unions=Array.from({length:t},()=>new Set());
 for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){
  const u=W[i]|W[j],a=2*d-weight(u);
  const s=t-Math.log2(a);
  if(!Number.isInteger(s)||s<1||s>=t)throw Error("intersection");
  unions[s].add(u);
 }
 for(let s=1;s<t;s++)if(unions[s].size!==mats.length*2**(s-1)*st[t][t-s]/(s===1?3:1))throw Error("rank 2 masks");
 const three=new Set();const c=t*(t-1)/2;
 for(let k=0;k<W.length;k++){
  const P=mats[k],switches=[];
  for(let i=0;i<t;i++)for(let j=0;j<i;j++){
   const [u,v]=P[i],[x,y]=P[j];
   switches.push(word(P.filter((_,l)=>l!==i&&l!==j).concat([[u,x],[v,y]])));
  }
  for(let i=0;i<switches.length;i++)for(let j=0;j<i;j++){
   const m=W[k]|switches[i]|switches[j];
   if(weight(m)!==2*d)throw Error("rank 3 union size");
   three.add(m);
  }
 }
 const target=t>=3?mats.length*c*(c-1)/2:0;
 if(three.size!==target)throw Error("rank 3 masks");
 if (t===3){
  const basis=new Map();
  for(let z of W){while(z){
   const p=z&-z;if(!basis.has(p)){basis.set(p,z);break;}z^=basis.get(p);
  }}
  let span=[0n];for(const w of basis.values())span=span.concat(span.map(x=>x^w));
  const exact=new Set();
  for(let i=1;i<span.length;i++)for(let j=1;j<i;j++)for(let k=1;k<j;k++){
   const a=span[i],b=span[j],c=span[k];if((a^b)===c)continue;
   const u=a|b|c;if(weight(u)<2*d)throw Error("rank 3 too small");
   if(weight(u)===2*d)exact.add(u);
  }
  if(exact.size!==target)throw Error("rank 3 exhaustive");
 }
 return {t,rank2:unions.slice(1).map(x=>x.size),rank3:three.size};
}
for(let t=2;t<=5;t++)console.log(check(t));
```
