# Any packet width needs at most one Pascal read per dyadic block and digit

The [one-diagonal formula at power-of-two widths](https://github.com/eliottcassidy2000/math/blob/1e764be7cc6890790c3e859cdda85e17d3138876/research/weil-gilbreath-live-packet-syndrome-collapses-to-diagonal.md) has a blockwise extension. Write a fixed width W as consecutive aligned dyadic blocks [a,a+L) from its binary expansion in decreasing block size, so L is a power of two and L divides a. Put r=t mod L, u=t−r for the syndrome digit at order t. The block contributes **zero unless u is a bit submask of a**. If it is, the contribution is
```
 S^(L−1−r) (1+S)^(m+1+a+r) b_i ,
```
where m and i are the same named cutoff and starting prime index as in the dyadic formula. Thus each digit uses at most popcount(W) marked Pascal reads, even if the width is odd or the duration exceeds a small constituent block.

**Proof.** For j<L the coefficient of z^t in (1+z)^(a+j) equals binom(a,u)binom(j,r) modulo two, since the bits of a and j are disjoint and t must split into those low and high slots. Summing binom(j,r)y^j over j<L gives y^r(1+y)^(L−1−r) by the Hasse derivative identity. Multiply by y^a and evaluate at y=1+S to get the rule. XOR the named contributions across blocks. For W=2^k+1 the last singleton contributes its old suffix bit only at t=0 or t=2^k; in particular at any short duration it alters only the first syndrome digit. This does not make the **actual incoming** parity word or integer carry identical at neighboring widths; those belong to different fixed cutoffs.

At constant boundary bits (1,1), compare the t-th digit against 1[t=0] XOR binom(W−1,t). The [arbitrary-boundary formula](https://github.com/eliottcassidy2000/math/blob/4b9e9c1e5b55cd4d5996f756ff380a49e3aaac02/research/fermat-gilbreath-mixed-boundary-jet-20261215.md) can also plug in the compressed vector without assuming constant traces. The [moving-cut register](https://github.com/eliottcassidy2000/math/blob/af4fa3ebc39a2ab68a1333a793c374dc235524df/research/gilbreath-dyadic-packet-cut-sliding-register.md) instead updates the actual boundary charges; these are complementary operations. The [residue-tree perspective](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests separating disjoint address levels before recombining them.

### Actual prime replay

Through 200,000, at widths 255,256,257,511,512,513 respectively, the eight-step suffix counts are **61,79,76,75,76,86** and the joint counts with eight actual integer unit carries are **0,1,0,0,1,0**. This tests the fixed constant trace, not the count of nonconstant equal-boundary traces. The two dyadic rows duplicate the previous exact replay. Width selection in a finite prefix does not bound the next prime gap, or provide an infinite low-charge supply.

```js
function scan(N){
 const sieve=new Uint8Array(N+1),P=[];for(let i=2;i<=N;i++)if(!sieve[i]){P.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
 const R=[];let H=32,hot=0;const parity=(i,d)=>{let q=0;for(let s=d;;s=(s-1)&d){q^=(P[i-s]>>1)&1;if(!s)return q;}};
 const specs=[255,256,257,511,512,513].map(W=>({W,n:0,ok:[0,0,0,0],joint:[0,0,0,0],pend:[],notBinary:0})),Ts=[1,2,4,8];
 for(let i=2;i<P.length;i++){
  let x=P[i]-P[i-1],d=1,newH=32,newhot=0,last=i-2;
  const mark=()=>{R[d]=x;if(x>2){newH=Math.max(newH,d);newhot=d;}};
  for(;d<=H&&d<=last;d++){const a=R[d];mark();x=Math.abs(a-x);}
  let skip=false;for(;d<=last;d++){if(x<=2){skip=true;break;}const a=2*parity(i-1,d);mark();x=Math.abs(a-x);}
  if(!skip)mark();if(x>2)throw Error("apex");H=newH;hot=newhot;
  for(const k of specs){
   k.pend=k.pend.filter(p=>{p.age++;const d=p.m+1;const val=d<=H?R[d]:2*parity(i,d);if(val!==2)return false;const t=Ts.indexOf(p.age);if(t>=0)k.joint[t]++;return p.age<p.max;});
   const L=i-1;if(L<2*k.W||i+8>=P.length)continue;const m=L-k.W;if(hot>=m+1){k.notBinary++;continue;}
   k.n++;let max=0;
   for(let t=0;t<8;t++){let bit=0, a=0; for(let L=2**Math.floor(Math.log2(k.W));L;L=L>>1){if(!(k.W&L))continue;const r=t%L,u=t-r;if((u&a)===u)bit^=parity(i-L+1+r,m+1+a+r);a+=L;}const end=((t&(k.W-1))===t?1:0)^(t===0?1:0);if(bit!==end)break;const j=Ts.indexOf(t+1);if(j>=0){max=t+1;k.ok[j]++;}}
   if(max)k.pend.push({m,age:0,max});
  }
 }
 return specs.map(({pend,...r})=>r);
}

console.log(scan(200000));
```
