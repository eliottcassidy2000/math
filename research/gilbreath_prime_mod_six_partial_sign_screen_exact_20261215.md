# An exact mod-six screen for shallow consecutive-prime blocks with partially freed signs

This refines [the exact mod-three signed relaxation](https://github.com/eliottcassidy2000/each-problem/blob/3d9478e4c6c1ffb2f81b6a6e6ff9a7d9e4471e42/gilbreath/mod-three-shallow-blocks-sharp-signed-relaxation.md) by retaining both the parity of the actual tape and a tunable number of actual comparison rows. It is relevant to the subset of [Chase–Hunter–Tao's shallow two-value problem](https://arxiv.org/html/2607.08712v1#S1.SS4) in which the positive value is divisible by six. It is still a necessary screen, not a proof of the actual block estimate, of an anchored wall bound, or of Gilbreath.

Take the true normalized half-gap row a_i=(p_(i+1)−p_i)/2−1 and target fold depth t≥1. Compute its first u−1 actual difference rows, for any 1≤u≤t, and allow each gate at depth u and deeper to choose either signed difference. The *support mod three* of row u remains fixed, because choosing a sign does not affect zero/nonzero. Equivalently compute support from the true row u but free the signs of its nonzero residues. For an output interval [i,j], let k=t−u and take the ancestor interval [i,j+k] in row u.

**Exact criterion.** The relaxed output interval can be all zero mod six iff:

1. the **true** depth-t parity row vanishes on [i,j]; and
2. if k=0, the true row-u residues vanish mod three there. If k≥1, the row-u mod-three support on [i,j+k] is either all zero or has no zero run of length k.

For (1), signs have no effect modulo two, even under a chain of dependent choices. For (2), the available signs allow nonzero residues mod three to be chosen independently at row u. On each later pair, 00 gives 0, exactly one input nonzero forces nonzero, and 11 may be cancelled or kept; all requested cancellations or noncancellations along a run are realizable by assigning signs on a path. If a zero run of length at least k has a neighboring nonzero inside the ancestor interval, that boundary gives a unique-path nonzero apex in the output. Otherwise every k-window sees a nonzero, so k−1 OR stages followed by one exact cancellation stage annihilate the entire interval. The two conditions are sufficient **together**, not merely two unrelated necessary screens, since the same selected sign acts trivially modulo two. Increasing u can only shrink the admissible class.

## One million consecutive primes

For the first million primes starting at 5, table entries give the longest relaxed all-divisible-by-six output block at each indicated choice of u, compared with the exact u=t case. This certifies a finite maximum, not an infinite law. Ties in maximum do not mean all windows are correctly identified.

| target t | u=1 | u=2 | middle u, value | u=t−1 | u=t |
|---:|---:|---:|---:|---:|---:|
| 3 | 16 | 11 | 2: 11 | 11 | 10 |
| 5 | 18 | 15 | 3: 15 | 13 | 13 |
| 8 | 24 | 23 | 4: 23 | 17 | 17 |
| 10 | 22 | 22 | 5: 22 | 20 | 19 |
| 12 | 20 | 20 | 6: 20 | 17 | 17 |
| 13 | 22 | 22 | 7: 22 | 20 | 18 |
| 15 | 20 | 20 | 8: 20 | 19 | 19 |
| 17 | 18 | 18 | 9: 18 | 18 | 18 |
| 20 | 21 | 21 | 10: 21 | 17 | 17 |

At depth 12 the mod-three-only screen allowed width 501,245, while adding the actual parity reduces the bound to 20. Holding the signs up to u−1 with u=10 reduces it to 17, the actual maximum. At depth 20, even u=18 still allows 21 versus actual 17; the signs in the final two layers are not always dispensable.

One cannot replace the missing comparison by another fixed low modulus read alone. The two consecutive prime quadruples (31,159,31,177,31,181,31,183) and (34,039,34,057,34,061,34,123) have the same **ordered** residues modulo 60. Their normalized gap triples are (8,1,0) and (8,1,30), whose depth-two apexes are respectively 6 and 22. The first is divisible by six and the second is not. This single fixed-wheel example makes no claim about arbitrary moduli.

## Replay and archive

The following exact replay rebuilds all required integer rows. For the support phase keep the most recent start of a forbidden zero k-window, plus the current all-zero suffix length. The depth-t last odd site prices the intersection of parity and the sign screen in one linear scan.

```js
function run(){
 const cap=15500000, p=new Uint8Array((cap>>1)+1);
 for(let a=3;a*a<=cap;a+=2)if(!p[a>>1])for(let b=a*a;b<=cap;b+=2*a)p[b>>1]=1;
 const P=new Int32Array(1000000);let n=0;for(let a=5;a<=cap&&n<P.length;a+=2)if(!p[a>>1])P[n++]=a;
 if(n!==P.length||P[n-1]!==15485917)throw Error("prime tape");
 const pos=new Int32Array(n), A=new Int32Array(n-1);
 for(let i=0;i<n;i++){pos[i]=i&&P[i]%3===P[i-1]%3?pos[i-1]:i;if(i)A[i-1]=(P[i]-P[i-1])/2-1;}

 const rows=[null];
 for(let t=1;t<=20;t++){
  for(let i=0;i<A.length-t;i++)A[i]=Math.abs(A[i+1]-A[i]);
  rows.push(A.slice(0,A.length-t));
 }
 function joint(t,u){
  const h=t-u,top=rows[u],bt=rows[t];
  if(!h){let r=0,b=0;for(const x of bt){r=x%6?0:r+1;b=Math.max(b,r);}return b;}
  let z=0,f=-1,par=0,max=0;
  for(let e=0;e<top.length;e++){
    z=top[e]%3?0:z+1;
    if(z>=h)f=e-h+1;
    if(e<h)continue;
    const j=e-h;if(bt[j]&1)par=j+1;
    const free=j-Math.max(par,f+1)+1, nulls=z>h?j-Math.max(par,e-z+1)+1:0;
    max=Math.max(max,free,nulls);
  }
  return max;
 }
 return [2,3,5,8,10,12,13,15,17,20].map(t=>[t,Array.from({length:t},(_,i)=>joint(t,i+1))]);
}
const got=run(),expected=[[2,[16,11]],[3,[16,11,10]],[5,[18,15,15,13,13]],[8,[24,23,23,23,21,21,17,17]],[10,[22,22,22,22,22,22,22,20,20,19]],[12,[20,20,20,20,20,20,20,18,18,17,17,17]],[13,[22,22,22,22,22,22,22,22,22,20,20,20,18]],[15,[20,20,20,20,20,20,20,20,20,20,20,20,20,19,19]],[17,[18,18,18,18,18,18,18,18,18,18,18,18,18,18,18,18,18]],[20,[21,21,21,21,21,21,21,21,21,21,21,21,21,21,21,21,21,21,17,17]]];
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error("scan");
const P=[];for(let i=5;i<35000;i+=2){let d=3;while(d*d<=i&&i%d)d+=2;if(d*d>i)P.push(i);}
const w=[[31159,31177,31181,31183],[34039,34057,34061,34123]];
for(const v of w){const i=P.indexOf(v[0]);if(P.slice(i,i+4).join()!==v.join())throw Error("not consecutive");}
if(w[0].some((x,i)=>x%60!==w[1][i]%60))throw Error("wheel");
```

The [CRT carrier in base 42](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) suggests proving that the two channels really share a legal sign choice; [ternary tournament port carries](https://github.com/eliottcassidy2000/math/commit/44d94b4e50ef8bfc463bdc6e6ae03f8cf3382e45) distinguish a finite phase label from its integer lift; the [signed-window semigroup replay](https://github.com/eliottcassidy2000/math/commit/64cb33e9d4b9a0a23d6af5d38c93931c6f5a2287) prices signed interval support by admissible addresses. Here those transfers organize the theorem; they do not infer any prime distribution or a uniform length estimate as t grows.
