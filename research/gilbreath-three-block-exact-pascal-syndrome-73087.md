# Three aligned Pascal blocks force 73,087 odd drivers forever

The genuine odd-prime prefix through 3,681,149 forces at least **73,087 odd half-gap drivers** on every later right edge, even after arbitrary positive-integer half-gap completions. The rooted ceiling (greatest allowable next half-gap, not necessarily the end of a hole-free interval) is at least **73,088**. At depth 57,344 or later, at least **8,991** odd drivers remain; a driver of height at most 8,992 strictly before then cannot dominate its suffix. Neither the actual next-gap bound nor the veto on deep or hot drivers is proved.

The small version already forces 9,020 odd drivers after prime 386,117. This combines the [one-block aligned weight anchor](https://github.com/eliottcassidy2000/math/blob/10531a770e9b2fc5fafb480c350ea743ef6c7016/research/littlewood-gilbreath-rooted-ceiling-32253-aligned-anchor.md) with an exact three-output syndrome cost. At the large anchor, counting only the union of low lanes gives 56,970; exploiting the actual high-digit constraints raises it to 73,087. This is complementary to [applying the anchor to a deep shifted row](https://github.com/eliottcassidy2000/math/blob/35c55b9abeb172349f3e93684cfe26901af2d2be/research/gilbreath-prime2-deep-dyadic-difference-weight-anchor.md).

## Three-block lemma

Let M be a power of two. Reverse the anchored half-gap parity word of length 4M−1. After any append, its known portion contains three adjacent complete M-blocks starting at qM. Their common start offset within the anchored word is s∈{0,…,M−1}. Write b for the full reversed gap parity word, c for its subset Pascal transform. By the self-inverse binary Pascal rule, after transforming each of the three known blocks in the low digit, the three observed bits of a lane u are
```
Y_j(u) = XOR_{v subset (q+j)} c_(vM+u), j=0,1,2.
```
Thus one odd driver in a lane contributes one three-bit generator. Number the lowest bit by j=0. The possible nonzero generators, by q modulo 4, are
```
q=0: 7,2,4
q=1: 7,5,6,4
q=2: 7,3,2,4
q=3: 7,5,1,6,4
```
To verify, a high-mask bit contributes the membership mask of that bit in the consecutive triple q,q+1,q+2; choosing several bits intersects their masks; the empty high mask gives 7. In the two classes that cross a multiple of four, the change of higher bits only adds the old-block and new-block masks. Both already occur, either from the low bits or the first higher bit raised by the carry.

The least number of distinct odd drivers producing a lane syndrome 0,…,7 is therefore the shortest XOR length:
```
0: 0 3 1 2 1 2 2 1
1: 0 2 2 2 1 1 1 1
2: 0 2 1 1 1 2 2 1
3: 0 1 2 2 1 1 1 1
```
Each generator can be represented by one actual high-mask index, and disjoint lanes cannot reuse a driver. The table is exact for those three block equations, not an assertion that actual prime edges reach the bounds. Row 2 is no larger entrywise than row 0; row 3 similarly dominates row 1. So for the unconditional minimum it suffices to price the whole suffix of lanes under row 2 and row 3, then take the smaller total. Do not minimize separately in each lane: q is shared. Every lane u≥t contributes only at depths ≥t.

The large-anchor tail at t=0,8192,…,57344 is 73087,63887,54717,45591,36368,27189,18097,8991. This uses the same [backward fold hole criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md): true driver mass bounds odd-driver count from below.

## Exact replay

```js
function cert(M,L){
 const z=new Uint8Array(L+1), p=[];
 for(let i=2;i*i<=L;i++)if(!z[i])for(let j=i*i;j<=L;j+=i)z[j]=1;
 for(let i=3;i<=L&&p.length<4*M;i+=2)if(!z[i])p.push(i);
 if(p.length!==4*M)throw Error("not enough primes");
 const g=Uint8Array.from(p.slice(1),(x,i)=>((x-p[i])/2)&1).reverse();
 function direct(k){let w=g.slice(k,k+M);for(let t=1;t<M;t*=2)for(let i=0;i<M;i+=2*t)for(let j=0;j<t;j++)w[i+t+j]^=w[i+j];return w}
 const C=Array.from({length:3},(_,b)=>{const w=new Uint32Array(M>>>5);direct(b*M).forEach((a,i)=>w[i>>>5]|=a<<(i&31));return w});
 const [A,B,D]=C,last=A.length-1, stride=M/256, best=Array.from({length:8},()=>[Infinity,-1]);
 const wt=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24};
 for(let s=0;s<M;s++){
  let mass=0,d2=0,d3=0;
  for(let j=last;j>=0;j--){
   const a=A[j],b=B[j],c=D[j];mass+=wt(a|b|c);d2+=wt((a&~b)|(b&c&~a));d3+=wt(b&~c);
   if((j&(stride-1))===0){let n=mass+Math.min(d2,d3),k=j/stride;if(n<best[k][0])best[k]=[n,s,d2<=d3?2:3]}
  }
  if(s%16381===0||s===M-1)for(let h=0;h<3;h++){let t=direct(s+h*M);for(let j=0;j<M;j++)if(((C[h][j>>>5]>>>(j&31))&1)!==t[j])throw Error("update")}
  if(s===M-1)break;
  for(let h=0;h<3;h++){
   let X=C[h],i=h*M+s,hi=(X[last]>>>31)^g[i]^g[i+M];
   for(let j=0;j<last;j++)X[j]^=(X[j]>>>1)|(X[j+1]<<31);
   X[last]=((X[last]^(X[last]>>>1))&0x7fffffff)|(hi<<31);
  }
 }
 return {M,last:p.at(-1),best}
}
const a=cert(8192,500000),b=cert(65536,4000000);
if(a.last!==386117||a.best.map(x=>x[0]).join()!=="9020,7881,6739,5594,4453,3339,2199,1081")throw Error("small certificate");
if(b.last!==3681149||b.best.map(x=>x[0]).join()!=="73087,63887,54717,45591,36368,27189,18097,8991")throw Error("large certificate");
console.log({a,b});
```
