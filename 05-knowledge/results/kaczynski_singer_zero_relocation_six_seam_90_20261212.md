# The Singer clock needs exactly six seams at order 90

2026-12-12. [Hadamard's one-seam test](https://github.com/eliottcassidy2000/math/commit/06467aa556e3270795b289265225fd047afcc759) shows that a fixed-center programmable wrap insertion goes directly from the Singer 73-clock to 86, fails at 88 and 90, and works again from 92. Allowing **arbitrarily many insertion seams but no moved marks** changes only one of those two intermediate gaps:

- At order **88**, no insertion at any number of seams works, even before imposing the programmable-sum test (the two tests agree here).
- At order **90**, programmable zero-relocation extensions exist, but every such extension uses **exactly six** old gaps. There are 36 insertions among the normalized opened profiles. One starts with
  \(\{0,28,30,38,52,53,57,64,70\}\)
  as the old opened Singer ruler, inserting \(2,1,0,1,4,0,5,0,4\) sites in its nine successive circular gaps. This gives
  \(\{0,30,33,41,56,61,65,77,83\}\) modulo 90. Its mark sum is 446, prime to 9, so translation and a unit dilation can normalize the sum as required by the cyclic reflection compiler.
- At 86 there are 18 one-seam schemes and 18 seven-seam schemes, with none at other positive seam counts. At 92 the nonzero counts at seam numbers \(1,4,5,6,7,8\) are \(36,36,18,54,90,54\), respectively.

The counts distinguish gap allocations after taking the 72 different affine-opened old profiles; they are not counts of distinct target affine classes. A seam here is an original gap between consecutive old marks, not a retained-arc surrogate (all nine marks are kept).

## Exact prefix search

An arbitrary zero-relocation insertion is a nonnegative length increment in each of the nine original cyclic gaps; the sum is \(M-73\). Allocate them from the first gap onward and maintain the final-modulus unsigned distance set on already placed marks. A repeated distance or the antipodal distance cannot be repaired by placing later marks, so discard that whole branch. Only the fixed final modulus is used in the distance test, even during prefix recursion. The last gap gets the remaining increment. The programmable-sum check is \(\gcd(\sum b,\gcd(9,M))=1\), as in Hadamard's note.

For order 88 the distinct-row test counts zero even when the programmable-sum filter is removed. For order 90 the count reported below uses that filter. Since all target distances are distinct, the 72 ordered differences cannot lie in a proper subgroup of the order-90 clock (whose largest proper subgroup has order 45), giving a connected contact graph after normalization.

```javascript

const A=[0,13,16,18,30,38,39,45,49],N=73;
const P=new Map;for(let u=1;u<N;u++)for(let a of A) {
 let b=A.map(x=>((x-a)*u%N+N)%N).sort((a,b)=>a-b);P.set(b.join(','),b);
}
function gcd(a,b){return b?gcd(b,a%b):a;}
function search(M){
const half=M/2,T=M-N,H=gcd(9,M),B=Array(9).fill(0),dLo=new Int32Array(M),dHi=new Int32Array(M),gs=Array(9).fill(0),ct=Array(10).fill(0),ex=Array(10).fill(null);let seen=0;
for(let k=1;k<M;k++){let u=Math.min(k,M-k);if(u<32)dLo[k]=1<<u;else dHi[k]=1<<(u-32);}
for(let D of P.values()){
 function go(i,left,seams,lo,hi,s){
  seen++;
  if(i===9){if(gcd(s,H)!==1)return;let z=seams+(left>0);ct[z]++;if(!ex[z]){gs[8]=left;ex[z]=[D.slice(),gs.slice(),B.slice()];}return;}
  for(let v=0;v<=left;v++){
   let x=D[i]+T-left+v,ok=true,l=lo,h=hi;
   for(let j=0;j<i;j++){let c=x-B[j];if((l&dLo[c])||(h&dHi[c])){ok=false;break;}l|=dLo[c];h|=dHi[c];}
   if(ok){B[i]=x;gs[i-1]=v;go(i+1,left-v,seams+(v>0),l,h,s+x);}
  }
 }
 go(1,T,0,half<32?1<<half:0,half<32?0:1<<(half-32),0);
}
return {M,ct,ex,seen};
}

for(const M of [86,88,90,92]){const s=search(M);console.log(s.M,s.ct,s.seen);}
if(search(88).ct.some(Boolean))throw Error("88");
const x=search(90);
if(x.ct.some((v,i)=>i===6?v!==36:v!==0))throw Error("90");

```
