# Rule 126 crossing triples stabilize two scales at a time near the longest lag

In the single-live-cell orbit, let \(L=2^m\) and call a triple of equally spaced live times in one positive column crossing if its first time lies in the preceding dyadic block and its other two lie in \([L,2L-1]\). Write \(H_L=\lfloor(2L-1)/3\rfloor\) for the maximum crossing lag. For fixed backoff \(j\ge0\) and \(L\ge8(j+1)\), there is an **exact bijection of the named triples** at lags \(H_L-j\) and \(H_{4L}-j\), in blocks \(L\) and \(4L\) respectively:
\[
(x,t_0,t_1,t_2)\longmapsto(x+2L,t_0+2L,t_1+4L,t_2+6L).
\]
Thus the counts in a fixed-width frontier band settle to two parity profiles in \(m\). This is a different stabilization from [fixed absolute lag](https://github.com/eliottcassidy2000/math/blob/086dbc7bac32b09943665342e642a7c8f45ca3b3/research/rule126-cross-reset-triples-exact-lag-counts.md), since the lag here grows with the block.

## Keep the reset address

Use the three-mask characterization in the cited work, with lag \(h=H_L-j\) and coordinates \(u,s,\epsilon\). Since \(h\ge L/2\), the interval for \(u\) has endpoints \(\lceil(h-1)/2\rceil\) and \(L-1-h\). Under \(L'=4L\) one has \(H_{L'}=H_L+2L\), so \(h'=h+2L\), both bounds on \(u\) advance by \(L\), and the bound \(2s+\epsilon\le2u+1-h\) is unchanged. Keep \(s,\epsilon\) and send \(u\) to \(u+L\).

For the first mask \(s\subseteq u\), only a new \(L\)-bit is set in \(u\). For the second mask the two operands are \(s+\lfloor(h+\epsilon)/2\rfloor\) and \(u+h\), both below \(L\): the first is at most \(u\) by the bound on \(2s+\epsilon\). Their added high bits are \(L\) and \(3L\), respectively, so the submask condition is unchanged. For the third mask the two operands are \(w=h-1-u\) and \(v=s+\lfloor(L-h+\epsilon)/2\rfloor\). Now \(w<L/2\). Also
\[
 v\le u+L/2-h\le 3L/2-1-2h\le L/6+2j+1<L/2 ,
\]
using \(h\ge2L/3-1-j\) and the stated bound on \(L\). The two operands gain \(L\) and \(L/2\) respectively, and their bitwise AND is unchanged. All three tests are preserved in both directions. Substituting in \(x=L-1-u+2s+\epsilon\) and \(t_0=L-h+u\) gives the asserted physical map.

**At the very edge** the multiplicity is two when \(m\) is even and one when \(m\) is odd, for \(L\ge2\). If \(L=3k+1\), then \(h=2k\), \(u=k\) is forced and the remaining bound permits only \(s=0\) with either parity. For \(L=3k+2\), \(h=2k+1\) and \(u=k\) again, but parity is forced to zero. The cited maximal-lag proof gives the \(s=\epsilon=0\) witness; in the even-\(m\) case \(L-h=k+1\) is even, so the extra parity does not change either of the remaining floor operands and is also valid. The respective columns are \(h,h+1\) and \(h-1\).

The first eight counts, ordered by backoff \(j=0,\ldots,7\), are \(2,3,18,3,2,3,18,3\) for even \(m\), and \(1,6,1,6,9,54,9,6\) for odd \(m\). The replay checks 647 exact address transports. This is the public Rule 126 orbit, not the Rule 30 center or the signed integer Gilbreath problem.

```js
function points(L,h){
 const ret=[];
 for(let u=Math.ceil((h-1)/2);u<=Math.min(h-1,L-1-h);u++)
  for(let e=0;e<2;e++)for(let s=0;2*s+e<=2*u+1-h;s++)
   if(!(s&~u)&&!((s+Math.floor((h+e)/2))&~(u+h))&&
       !((h-1-u)&(s+Math.floor((L-h+e)/2))))ret.push([u,e,s]);
 return ret;
}
let tests=0;
for(let L=8;L<=1<<17;L*=2)for(let j=0;j<=Math.min(64,Math.floor(L/8)-1);j++){
 let h=Math.floor((2*L-1)/3)-j, A=points(L,h),B=points(4*L,h+2*L);
 if(JSON.stringify(A.map(([u,e,s])=>[u+L,e,s]))!==JSON.stringify(B))throw Error([L,j]);
 tests++;
}
console.log(tests);
for(let L of [256,512]){
 const h=Math.floor((2*L-1)/3);
 console.log(L,Array.from({length:24},(_,j)=>points(L,h-j).length));
}
```
