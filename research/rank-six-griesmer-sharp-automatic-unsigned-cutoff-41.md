# The exact unsigned rank-six Griesmer lift cutoff is 41

Every literal Boolean rank-six bank at binary Griesmer length and binary margin **at least 41** retains that margin over every prime. At margin **40** there is an 80-column Griesmer-optimal unsigned bank with margin only **39 over F₃**. Thus the onset is 41. This closes the last margin in [Shannon's cutoff 42](https://github.com/eliottcassidy2000/abstract-structures/blob/b4c451694b356d008b77867508e53ce6ff3e63a4/abstract-concepts/robust-rank-six-every-binary-bank-from-margin-42.md), using [Gauss's divisible parity packet](rank-six-griesmer-automatic-lift-99-divisible-slack.md), the [Kiermaier–Kurz length theorem](https://arxiv.org/abs/1707.00650), and two short named spectral checks. It is not a height or absolute-shtuka result.

## The slack at the last open margin

Use the earlier notation: binary slack s_t≥0 has total B=105 at m=41, and all binary cut weights are divisible by 16. For an odd zero trace Z and its Walsh transform W, the retained margin C satisfies
```
32(C−41) = 41(32−|Z|) + Σ W(t)s_t.
```
The odd part of s is either the full nonzero cube or the 31 nonzero points of a hyperplane. Removing this parity packet leaves twice an 8-divisible bank a. The full-cube packet would leave length 21, impossible by the length semigroup <8,12,14,15>. Thus a has length 37, and the hyperplane packet contributes at least D=32−|Z|. Since the least 8-divisible length congruent to 5 mod 8 is 29, every a_t≤15: remove 16 copies of any heavier label and the code remaining would have forbidden length 21.

For any binary direction v, the residual zero-cut length of s lies in <8,12,14,15> and is 9 mod 16, hence at least 41. We retain Shannon's single-cut and two-minimum-cut lower bounds from this fact. Also it suffices to make the final numerator strictly greater than −32, since C is integral.

## Ordinary traces: the two remaining shapes

Place the 37 units of a greedily on the most negative coefficients with at most 15 per label, and use the preceding residual-cut bounds. The finite trace replay leaves only these ordinary shapes:

* **D=12, one coefficient −12, and four coefficients −4.** The bound is exactly −32, requiring a_t=15 on the worst coefficient and all 22 remaining units on the four indicated labels. For each pair of those four labels there is a binary cut vanishing on t and selecting exactly that pair (explicitly tested below). Thus all six pair sums of those multiplicities are divisible by 8. All four are congruent to one another and are each 0 or each 4 mod 8. Their total cannot be 22.
* **D=11, two coefficients −9, all others at least −3.** The two worst labels span a binary plane. At least 15 units of a lie outside this plane, so the numerator is at least 451+11−2(9·22+3·15)=−24. To prove this spill bound, project onto the quotient by that plane. A positive length E<15 gives an 8-divisible multiset all of whose nonzero codeword weights on its span are 8. Boolean inversion makes it a constant-multiplicity simplex of dimension ℓ=1,2,3, with multiplicity b=8/2^(ℓ−1) and E=16−b. In each nonzero fiber, record the three nonzero binary linear functionals of its two lifted coordinates. For each functional the resulting count vector c must be 4-divisible, because changing a quotient functional changes the weight by 8−2 times the weight read on c. Each c entry is between zero and b. The three counts in each fiber must be the marginals of one nonnegative 2×2 integer table of total b. The replay exhausts only 3, 9, and 17 possible 4-divisible vectors for the respective dimensions, rejecting all triples with the joint margins and the inside-plane congruences. If E=0, an 8-divisible multiset on three plane labels has total 0 or 4 mod 8, not 37.

## The remaining exceptional trace: keep the Walsh signs

The two exceptional traces have D=10 and exactly one coefficient W(t)=−18. Pair outside labels {w,w+t} and let E be the outside slack. On the affine slice v·t=1 the cut lengths R(v) average E/2 and are all at least 41, so E=82+k with k≥0. Write j(v)=(R(v)−41)/16; its total is k. Fourier inversion on this affine slice gives
```
s_w − s_(w+t) = Σ_(v·t=1) j(v) (−1)^(v·w).
```
Each outside pair is either (0,0), (−2,6), or (6,−2) in W. Let P be the mass in the nonzero pairs, and let U be the sum of their signed pair differences, with sign chosen as (W(w)−W(w+t))/8 for the representative w. Then the outside contribution is 2P+4U, and P≥|U|. For either exceptional trace the transform of the fifteen signs on the v-slice has values −5 and 3 (exact replay), so U≥−5k. The outside contribution is consequently at least −10k, and the numerator is at least −4+8k. This suffices for k≥1, and in fact suffices by integrality even when k=0. A bound on the absolute values alone misses this cancellation.

## Sharpness at margin 40

Take slack s_31=24, s_32=s_63=8, with all other slacks zero, labeling directions by six-bit integers. The corresponding column multiplicities are
```
x_v = (24 [31·v=1]+8 [32·v=1]+8 [63·v=1])/16
```
where dot products are binary. They are nonnegative integers since 63=31 XOR 32. The bank has length 80 and binary distance 40. For the F₃ functional given by the sum of the first five coordinates, the direction 31 has Walsh weight −18 and 32 and 63 both have weight zero. Thus the odd margin is 40+(400−432)/32=39. The replay verifies these counts directly.

## Reproducible last-margin check

For p>14 every nonzero minor of a Boolean matrix of rank at most six is a p-unit by the bordered sign-matrix Hadamard bound. Any proper Boolean zero trace over such a p is contained in a proper Boolean zero trace over F₁₇ by rank invariance, so bounding the latter suffices. Permutation of coefficients preserves the argument; enumerate sorted coefficient lists for the six indicated primes. Margin ≥42 is the previously established result.

```js

function classifyE(l){
 const E=16-(8>>(l-1)), b=16-E, n=(1<<l)-1, cs=[];
 function search(a){if(a.length===n){
  for(let v=1;v<=n;v++){let t=0;for(let j=1;j<=n;j++)if(pc(v&j)&1)t+=a[j-1];if(t%4)return;}
  cs.push(a);return;
 }for(let c=0;c<=b;c++)search([...a,c]);}search([]);
 let work=0,ans=[], inside=[];
 const S=37-E;
 for(let x=0;x<=Math.min(15,S);x++)for(let y=x;y<=Math.min(15,S-x);y++){let z=S-x-y;if(z>=y&&z<=15)inside.push([x,y,z]);}
 for(const a of cs)for(const c of cs)for(const d of cs){
 const x=a.reduce((s,v)=>s+v,0),y=c.reduce((s,v)=>s+v,0), z=d.reduce((s,v)=>s+v,0);
 if(!inside.some(([u,v,w])=>(x+u+v)%8===0&&(y+u+w)%8===0&&(z+v+w)%8===0))continue;
 if(a.every((v,i)=>{const a1=c[i],a2=d[i], q=v+a1-a2;return q%2===0&&q>=0&&q<=2*Math.min(v,a1)&&v+a1-q/2<=b;})){
 work++;if(ans.length<5)ans.push([a,c,d,x,y,z]);
 }
 }return {E,b,count:cs.length,inside,work,ans};
}
const pc=x=>{let k=0;while(x){k++;x&=x-1}return k};
if([1,2,3].some(l=>classifyE(l).work!==0))throw Error("short quotient");
const pval=(u,v)=>pc(u&v)&1, B=105,m=41;
for(const p of [3,5,7,11,13,17]){
 const a=Array(6).fill(0); let count=0;
 function cone(i,lo){
 if(i<6){for(let j=lo;j<p;j++){a[i]=j;cone(i+1,j);}return;}
 if(!a[5])return;
 const W=Array.from({length:64},(_,v)=>a.reduce((x,c,j)=>x+c*(v>>j&1),0)%p===0?1:0);
 for(let b=1;b<64;b*=2)for(let v=0;v<64;v+=2*b)for(let j=0;j<b;j++){
  const x=W[v+j],y=W[v+j+b];W[v+j]=x+y;W[v+j+b]=x-y;
 }
 const D=32-W[0];if(!D)return;
 const u=W.slice(1).sort((a,b)=>a-b),w=u[0];
 if(D*m+D+2*(15*u[0]+15*u[1]+7*u[2])> -32)return;
 let g=-64;
 for(let v=1;v<64;v++)g=Math.max(g,Math.min(...W.slice(1).filter((_,j)=>!pval(j+1,v))));
 if(D*m+B*w+41*(g-w)>-32)return;
 const low=W.flatMap((x,j)=>j&&x===w?[j]:[]);
 if(low.length<=2){
  const sum=low.length===2?low[0]^low[1]:0;
  const gap=Math.min(...W.filter((x,j)=>j&&!low.includes(j)&&j!==sum).map(x=>x-w),low.length===2?(W[sum]-w)/2:Infinity);
  if(D*m+B*w+82*gap> -32)return;
 }
 if(D===11&&low.length===2&&w===-9&&u[2]>=-3)return;
 if(D===12&&low.length===1&&w===-12&&u[1]===-4){
  const s=W.flatMap((x,j)=>j&&x===-4?[j]:[]),t=low[0];
  if(s.length!==4||u[5]<0)throw Error("boundary weights");
  for(let c=0;c<4;c++)for(let d=c+1;d<4;d++)if(!W.some((_,v)=>v&&!pval(t,v)&&s.every((x,i)=>pval(x,v)===(i===c||i===d?1:0))))throw Error("missing pair");
  return;
 }
 if(D===10&&low.length===1&&w===-18){
  const t=low[0],P=W.flatMap((x,j)=>j&&j<(j^t)?[[j,x,W[j^t]]]:[]);
  if(P.some(([,x,y])=>!(x===0&&y===0)&&!((x===-2&&y===6)||(x===6&&y===-2))))throw Error("pair values");
  const V=W.flatMap((_,v)=>pval(t,v)?[v]:[]);
  for(const v of V)if(P.reduce((x,[j,a,b])=>x+(a-b)/8*(-1)**pval(j,v),0)<-5)throw Error("pair phase");
  return;
 }
 throw Error(JSON.stringify([p,a,D,u]));
 }
 cone(0,0);
}
const X=Array.from({length:64},(_,v)=>(24*pval(v,31)+8*pval(v,32)+8*pval(v,63))/16);
if(X.reduce((s,x)=>s+x,0)!==80||Math.min(...X.slice(1).map((_,j)=>X.reduce((s,x,i)=>s+x*pval(i,j+1),0)))!==40||
 X.reduce((s,x,v)=>s+x*(pc(v&31)%3===0?0:1),0)!==39)throw Error("counterexample");

```
