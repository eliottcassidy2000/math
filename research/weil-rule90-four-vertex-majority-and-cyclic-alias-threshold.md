# The four-vertex Rule 90 microcosm: XOR edges, majority class, exact cyclic aliases

The [depth-three tournament atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/depth-three-gilbreath-tournament-address-and-ray-hats.md) labels all 64 comparison chambers on four sites. Here we use a smaller **eight-board parity model** to separate what the XOR overlap preserves from what forgetting vertex labels preserves. It is not the 64-chamber real sign atlas or an identification with arbitrary prime-gap fold chambers.

## From three overlapping bits to a tetrahedral tournament

Let S shift a binary tape and use D=1+S (Rule 90 in moving coordinates). At a dyadic stride s, D^s=1+S^s. Sample four successive sites at that stride and let a,b,c be their three adjacent comparison bits after the first stride fold. Put an edge bit on an ordered earlier/later pair, reversing the forward orientation for bit one, as follows:
```
01=a       12=b       23=c
02=a+b     13=b+c     03=a+c.
```
Here sums are XOR. The first two long edges are the one-step neighboring folds and the last is their XOR, so the shared interior b cancels. In terms of an input tape x at the four sites, the last bit is x₀+x₁+x₂+x₃, the third stride fold; at dyadic stride this is a literal Pascal/Rule 90 address.

The XORs of the three named edge bits on faces 012,123,013,023 are respectively **0,0,b,b**. These are ordered comparison checks, not the directed-triangle indicators. The marked faces restore the missing middle bit. By contrast, after forgetting vertex names only two tournament types occur: transitive (score multiset 0,1,2,3) and strongly connected (1,1,2,2). The latter occurs exactly when **at least two of a,b,c are 1**. The oriented graph therefore forgets to majority, not parity. This is an eight-case check; see the replay.

Writing M_i=maj(a_i,a_(i+1),a_(i+2)) along one stride component, its consecutive derivative is
```
M_i + M_(i+1) = (a_i+a_(i+3))(a_(i+1)+a_(i+2)).
```
Expand majority as ab+ac+bc over F₂: the overlapping product cancels and the remaining four terms factor. Thus the unlabeled tournament stream has an exact quadratic interaction of two XOR comparisons, invisible to a parity-only account of the class.

## What the unlabeled class plus the marked long edge still forgets

On a cyclic component of length L, retain both outputs at every site: the class M_i and the marked long edge a_i+a_(i+2). Two visible tapes in the same fiber differ by a sequence fixed by a two-site shift. For odd L it is constant; a nonzero constant complements every majority, so no ambiguity survives. For even L a difference may also flip just one sublattice. For a window with endpoints both flipped, majority stays the same exactly when the endpoints were unequal. For a window with its middle alone flipped, majority stays the same exactly when the endpoints were equal. Therefore an alias exists exactly when one sublattice is alternating and the other constant, and the alias flips precisely the alternating one. It is possible only if 4 divides L. When it is possible there are exactly eight exceptional tapes forming four two-element fibers; all other fibers are singletons.

There is a sharper threshold if the visible tape is genuinely a **depth-r Rule 90 output** on that stride component, rather than a freely chosen parity tape. The image consists of the cyclic words divisible by (1+X)^r in F₂[X]/(X^L−1). Every exceptional tape is 4-periodic with an odd-weight four-letter word. Its polynomial is this four-letter polynomial times (X^L−1)/(X^4−1). Writing L=2^ν m with m odd, its exact (1+X)-valuation is 2^ν−4. Consequently the four double fibers exist in the depth-r image **iff 2^ν≥r+4** (and ν≥2); otherwise the two observables determine the whole visible tape uniquely. At one fold, the first real alias can occur at L=8, not L=4. At depth 27 the first dyadic length is 32; at depth 127 it is 256. On several stride components the classification applies separately. Even when the visible tape is unique, the top tape is still determined only modulo the kernel of the prescribed fold.

These counts distinguish a true cyclic fold image from arbitrary labeled tournaments. They do not derive integer heights, a prime-gap rank receipt, or a global arithmetic gluing law. [Prior overlapping Rule 90 / Collatz marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-27-rule-90-overlap-depth-127-extreme-marks.md) track the endpoint cancellation separately.

## Independent finite replay

All eight local boards and the complete clean and one-fold-image fiber tables through L=16 are checked below; the arbitrary-depth threshold is the polynomial argument.

```js
function checkMicrocosm(){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){
  const e=[a,a^b,a^c,b,b^c,c],d=[0,0,0,0];
  E.forEach(([i,j],t)=>d[e[t]?j:i]++);
  if(d.sort().join("")!==((a+b+c>=2)?"1122":"0123"))throw Error("class");
  if((e[0]^e[1]^e[3])||(e[3]^e[4]^e[5])||((e[0]^e[2]^e[4])!==b)||((e[1]^e[2]^e[5])!==b))throw Error("faces");
 }
 const res=[];
 for(let L=3;L<=16;L++){
  const obs=x=>{let y=0,z=0;for(let i=0;i<L;i++){
   const a=x>>i&1,b=x>>((i+1)%L)&1,c=x>>((i+2)%L)&1;
   y|=Number(a+b+c>=2)<<i; z|=(a^c)<<i;
   const d=x>>((i+3)%L)&1;
   if((Number(a+b+c>=2)^Number(b+c+d>=2))!==((a^d)&(b^c)))throw Error("derivative");
  }return [y,z].join("/")};
  const A=new Map(),B=new Map();for(let x=0;x<1<<L;x++){
   const m=obs(x);A.set(m,(A.get(m)||0)+1);
   let parity=0;for(let v=x;v;v&=v-1)parity^=1;
   if(!parity)B.set(m,(B.get(m)||0)+1);
  }
  const aliases=M=>[...M.values()].filter(m=>m>1);
  const aa=aliases(A),bb=aliases(B);
  if(aa.length!==(L%4===0?4:0)||bb.length!==(L%8===0?4:0)||[...aa,...bb].some(x=>x!==2))throw Error(L);
  res.push([L,aa.length,bb.length]);
 }
 return res;
}
console.log(checkMicrocosm());
```
