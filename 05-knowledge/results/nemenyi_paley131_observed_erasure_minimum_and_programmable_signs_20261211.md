# Seven fixed Paley(131) probes suffice when zero signs are observable or programmable

The reflected read of a squared address \(s\in\{x^2:x\in\mathbb F_{131}\}\) at square offset \(t^2\) is \(\chi(t^2-s)\). The [fixed adversarial-erasure minimum is eight](https://github.com/eliottcassidy2000/math/commit/af50d67eda910552aebf614e09cf3a5c9bb7bdf4); the [adaptive minimum in that model is seven](https://github.com/eliottcassidy2000/math/commit/0f8c18751a31edfbba3c64539021f5b8800ebc6b). If the zero is **observable**, seven fixed probes are necessary and sufficient. Moreover the same seven probes work with **binary outputs alone** if the zero's replacement sign may be programmed separately for each offset.

Use square offsets
\[
(1,3,4,7,12,21,129)
\]
with roots \((1,38,2,20,55,26,28)\). Replace a zero at an offset by the sign in
\[
(-,-,+,-,-,-,+).
\]
The resulting seven-bit labels of all 66 squared addresses are distinct. This replaces the eighth physical probe by a deterministic local convention, not by allowing an adversary to choose the sign. It preserves the [specified-midpoint CRT test](https://github.com/eliottcassidy2000/math/commit/83dcfe641de9e91856d1c790b66c2e50561e7b99); it does not force a progression in a dense set.

## Exact lower bound when zero is observable

An observable zero identifies the address outright: there is exactly one address at which an offset can emit zero. Thus after a prefix, only buckets of addresses with the same nonzero binary prefix can still collide. If \(r\) probes remain, each bucket can split into at most \(2^r\) all-nonzero words and \(r\) additional addresses identifiable by a zero. Any bucket larger than \(2^r+r\) can be discarded as an impossible branch. With one offset left, intersect the sets of offsets that distinguish every unresolved pair in each bucket, now allowing a difference between zero and either sign.

A universal bank of six distinct offsets has a nonzero offset. Multiplying offsets and unknown addresses by the inverse of that **square offset** preserves every sign and sends it to 1. The replay fixes 1, enumerates all remaining offsets in increasing order (including the possibility of 0), and uses only the capacity and final-pair pruning just described. No six-offset bank survives. Smaller banks could be extended to six, so none works either. For a programmed binary read, necessity of at least seven also follows directly from \(2^6<66\).

## A general criterion for programming the zeros

A distinct offset bank erases each address at most once, and no two different addresses erase in the same coordinate. The no-zero addresses occupy ordinary binary cube vertices and must already be distinct. Each erased address has exactly two possible binary labels, an edge of the binary cube. Form a graph of these edges and mark the vertices already occupied by no-zero addresses as blocked. Programming the zeros is possible exactly when every connected component has at least as many free vertices as edges: equivalently, each component is a tree with at most one blocked vertex, or unicyclic with none. Necessity is counting endpoints. For a tree orient away from a blocked vertex (or any chosen root if unblocked) and assign each edge its child endpoint. For a unicyclic component orient its cycle consistently and its branches outward. Since only one address emits zero at a particular offset, these assignments really can be made independently in the probe encoding.

For the seven-offset bank above the seven edges are disjoint and none has both ends blocked. The selected signs are one such programming. Even a single shared bit saying “some zero occurred” would suffice for this bank, if the seven signs at those zero positions were otherwise filled arbitrarily.

## Exact replay

~~~js
function minBank(p,m,robust=true){
 const R=new Int8Array(p).fill(-1);R[0]=0;
 for(let j=1;j<p;j++)R[j*j%p]=1;
 const S=[...R.keys()].filter(j=>R[j]>=0),n=S.length, bits=S.map((_,i)=>1n<<BigInt(i)),full=(1n<<BigInt(n))-1n;
 const B=S.map(t=>{
  let L=0n,H=0n;
  for(let j=0;j<n;j++){
   const r=R[(t-S[j]+p)%p];
   if(robust?r>=0:r>0)H|=bits[j];if(robust?r<=0:r<0)L|=bits[j];
  }
  return [L,H];
 });
 const pool=[...S.keys()].filter(j=>j!==1);
 const sep=new Map();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let t=0n;for(let q=0;q<n;q++)if(robust?(R[(S[q]-S[i]+p)%p]*R[(S[q]-S[j]+p)%p]===-1):(R[(S[q]-S[i]+p)%p]!==R[(S[q]-S[j]+p)%p]))t|=bits[q];
  sep.set(bits[i]|bits[j],t);
 }
 const tail=[0n];for(let i=pool.length-1;i>=0;i--)tail.unshift(tail[0]|bits[pool[i]]);
 const visits=Array(m+1).fill(0);
 function cut(L,id,max){
  const [a,b]=B[id],Z=[];
  for(const k of L){
   const x=k&a,y=k&b;
   for(const w of [x,y])if(w&&(w&(w-1n))){
    let z=w,c=0;while(z&&c<=max+(robust?0:(Math.log2(max)|0))){z&=z-1n;c++;}
    if(robust?c>max:c>max+(Math.log2(max)|0))return null;
    Z.push(w);
   }
  }
  return Z;
 }
 function dfs(L,j,rem,F){
  visits[rem]++;
  if(rem===1){
   let candidates=tail[j];
   for(const z of L){for(let x=z;x;x&=x-1n)for(let y=x&(x-1n);y;y&=y-1n){candidates&=sep.get((x&-x)|(y&-y));if(!candidates)return null;}}
   if(candidates){const i=bits.indexOf(candidates&-candidates);return [...F,i];}
   return null;
  }
  for(let i=j;i<=pool.length-rem;i++){
   const L1=cut(L,pool[i],1<<(rem-1));
   if(L1){const q=dfs(L1,i+1,rem-1,[...F,pool[i]]);if(q)return q;}
  }
  return null;
 }
 const result=dfs(cut([full],1,1<<(m-1)),0,m-1,[1]);
 return {visits, result:result?.map(i=>S[i])??null};
}
const no6=minBank(131,6,false), yes7=minBank(131,7,false);
if(no6.result!==null||String(yes7.result)!=="1,3,4,7,12,21,129")throw Error("search");
const S=yes7.result,flip=[0,0,1,0,0,0,1],p=131,R=new Int8Array(p).fill(-1);
R[0]=0;for(let i=1;i<p;i++)R[i*i%p]=1;
const W=new Set();
for(let x=0;x<p;x++)if(R[x]>=0){
 let m=0;for(let j=0;j<S.length;j++){
  const r=R[(S[j]-x+p)%p];m|=(r===0?flip[j]:+(r>0))<<j;
 }
 if(W.has(m))throw Error("binary encoding");W.add(m);
}
console.log({no6,yes7,coded:W.size});
~~~
