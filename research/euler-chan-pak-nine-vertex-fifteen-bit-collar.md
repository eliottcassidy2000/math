# Nine vertices buy fifteen bits for the strong modular collar

Extend [Hadamard's exact one-arc collar](https://github.com/eliottcassidy2000/math/blob/4b8315bb7e39c9b2e6e26e5c5207fb22ae6d457c/research/hadamard-chan-pak-strong-tournament-modular-collar.md). Write h(T) for the Hamilton-path count and P2(T) for the ordered two-slot path-cover count, with empty slots allowed. If T→u→v→T with u,v new singletons, then h(C(T))=h(T)+P2(T). Both statistics multiply under ordered joins before the wrapper.

Here are two reproducible blocks. A row mask lists precisely the vertices to which that row points.

- Order 8: masks `[46,240,90,66,169,140,177,13]`; h=599, P2=8192=2^13.
- Order 9: masks `[408,265,267,480,430,7,183,38,224]`; h=1957, P2=32768=2^15.

The nine-vertex block gives **15/9 = 5/3 bits per padding vertex** rather than the prior certified 8/6=4/3. More precisely r copies give
    h(C(B^r→T)) = 1957^r h(T) + 2^(15r) P2(T).
After dividing by the fixed odd factor modulo 2^d, this recovers h(T) through **15r+2 bits** for every core with at least two vertices, since P2(T) is always divisible by four in that regime. Thus 9 ceil(max(0,d−2)/15)+2 added vertices suffice for the decoded strong probe at precision d; the eight-vertex block is better at some intermediate precisions. For mod 16,384 it needs just eight padding vertices before the public two-vertex wrapper (the correction already vanishes mod 2^15).

These blocks are certified witnesses, not universal optima at orders 8 and 9. Division by the known odd factor is essential: ordinary exact path counts are not preserved. The diameter of the wrapped tournament remains at most three.

## Independent replay by counting actual paths on subsets

```js
for(const [a,h,p] of [[[46,240,90,66,169,140,177,13],599,8192],[[408,265,267,480,430,7,183,38,224],1957,32768]]){
 const n=a.length,M=(1<<n)-1,H=Array(M+1).fill(0);
 H[0]=1;
 function walk(v,S){
  if(!S)return 1;
  let z=0;for(let j=0;j<n;j++)if((S>>j&1)&&(a[v]>>j&1))z+=walk(j,S^(1<<j));
  return z;
 }
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(((a[i]>>j&1)+(a[j]>>i&1))!==1)throw Error("arc");
 for(let S=1;S<=M;S++)for(let j=0;j<n;j++)if(S>>j&1)H[S]+=walk(j,S^(1<<j));
 if(H[M]!==h||H.reduce((z,x,S)=>z+x*H[S^M],0)!==p)throw Error("count");
}
```
