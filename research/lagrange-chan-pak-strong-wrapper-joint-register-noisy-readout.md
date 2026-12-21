# The same-order strong wrapper can protect both integer registers

[Weil's fixed-order wrapper](https://github.com/eliottcassidy2000/math/blob/78d620b965de7bfba38dc57fbd5a2fe5d2c8421b/research/weil-chan-pak-same-order-strong-wrapper-noisy-readout.md) protects the Hamilton count H against bad reports. In the transitive-only family the most significant retained bit of the two-path-cover count P is read only at k=0, so the same error guarantee does not protect both registers. The [exact-versus-noisy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) suggests putting redundancy at the missed observation layer. Vary the tournament on the opposite leg instead of always making it transitive.

## Two classes of probes

With k ordinal vertices appended to the host, use the cyclic triple of the padded host, one singleton, and any tournament V of size R−k. It is strong of order m+R+1. Writing H_V and P_V for that leg's two counts, Weil's four run patterns give the response
```
W(k,V) = (3 H_V−P_V) H + 2^k (P_V−H_V) P.
```
H_V is odd by Rédei's theorem and P_V is even (swapping the two ordered disjoint slots acts freely on a nonempty host, even when one slot is empty). The first coefficient is always odd. The second is odd iff k=0. A pair with one probe of each kind has odd determinant, so recovers *both* registers exactly over the integers from valid reports, or modulo every 2^s.

Suppose a fixed bank uses d0 probes with k=0 and d1 with k>0. Two distinct register pairs over Z/(2^s) cannot agree on one probe of each kind, so their response distance is at least min(d0,d1). It is exactly that in the unrestricted affine register model. In fact (ΔH,ΔP)=(0,2^(s−1)) changes only class k=0, while (2^(s−1),2^(s−1)) changes only class k>0. This lower bound is algebraic, not a claim that those differences are realized by actual same-order hosts. Over the integers the odd determinant gives the same sufficient distance bound, without asserting the modular lower bound for that domain.

Thus the sharp fixed budget in that affine modular model is 2(2t+e+1) probes for t arbitrary wrong answers and e erasures, when 2t+e+1 distinct probes of each type can be built. Indeed a distance at most 2t+e makes two records indistinguishable after erasing e differing positions and assigning the rest between the two error sets; a greater distance gives unique decoding.

## The first two fixed ambient orders

For one wrong report take R=4. The following six rows (coefficient of H, coefficient of P) do the job:
```
k=0: (-13,15), (-15,21), (-17,27)
k>0: (-5,14), (-3,18), (-1,12)
```
All are realized by actual strong hosts of order m+5. For two wrong reports take R=5 and five rows from each class; the replay lists eight and seven available, respectively. This uses ten reads of order m+6. These ambient increments are first in the affine model for this particular wrapper when using *distinct coefficient pairs*: a three-vertex opposite leg offers only two k=0 pairs, and a four-vertex leg offers only three. Relabeled repeats of a coefficient pair or other wrappers are not excluded; actual-host constraints could also improve the lower bound. No linear combination of separate reports is asserted to be a single prescribed tournament count.

## Replay

At most five vertices are needed to build the possible opposite legs. This enumerates their distinct count pairs and checks 1,650 actual wrapped path counts directly.
```js
console.log((()=>{

function counts(N,e){
 const d=Array.from({length:1<<N},()=>Array(N).fill(0));
 for(let i=0;i<N;i++)d[1<<i][i]=1;
 for(let s=1;s<1<<N;s++)for(let i=0;i<N;i++)if(d[s][i])for(let j=0;j<N;j++)if(!(s>>j&1)&&e(i,j))d[s|1<<j][j]+=d[s][i];
 const h=d.map(row=>row.reduce((a,b)=>a+b,0));h[0]=1;
 return [h.at(-1),h.reduce((s,x,i)=>s+x*h[(1<<N)-1-i],0)];
}
function old(N,w){const x=Array.from({length:N},()=>Array(N).fill(false));let k=0;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){x[i][j]=!!(w>>k++&1);x[j][i]=!x[i][j];}return (i,j)=>x[i][j];}
const V=[];
for(let n=1;n<=5;n++){
 const M=new Map();
 for(let w=0;w<1<<(n*(n-1)/2);w++){
  const hp=counts(n,old(n,w));
  if(!M.has(hp.join()))M.set(hp.join(),[w,...hp]);
 }
 V.push([...M.values()]);
}const rows=(R,k)=>V[R-k-1].map(([w,H,P])=>[k,w,3*H-P,(P-H)*2**k]);
const pairs=[4,5].map(R=>[rows(R,0),Array.from({length:R-1},(_,i)=>rows(R,i+1)).flat()]);
for(const [A,B] of pairs)for(const [,,a,b] of A)for(const [,,c,d] of B)if(!((a*d-b*c)&1))throw Error("nonunit");
let checked=0;
for(let n=1;n<=4;n++)for(let w=0;w<1<<(n*(n-1)/2);w++){
 const e=old(n,w),[H,P]=counts(n,e);
 for(let R of [4,5])for(let k=0;k<R;k++)for(const [z,,a,b] of rows(R,k).map(([j,w,a,b])=>[w,j,a,b])){
  const f=old(R-k,z), block=i=>i<n+k?0:i===n+k?1:2;
  const edge=(i,j)=>{const u=block(i),v=block(j);if(u!==v)return (u+1)%3===v;
   if(u===0&&i<n&&j<n)return e(i,j);
   if(u===2)return f(i-n-k-1,j-n-k-1);
   return i<j;};
  if(counts(n+R+1,edge)[0]!==a*H+b*P)throw Error("probe");
  checked++;
 }
}
return [pairs,checked];
})());
```
