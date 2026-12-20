# Two sharp transients, one for each lifted endpoint parity

In the depth-four cap-nine recurrent component of the 105-wheel, encode state as terminal residue and four last half-gaps. Start the residue representative r in [0,104] and prescribe a displacement D; let b=floor((r+D)/105) mod 2 be the ending wrap bit. The sharp thresholds for the +210 displacement / +44 appended-cell transfer in the two endpoint sectors are

| Ending wrap bit | Last mismatch D | Source | Sink | Cells at D and D+210 | Threshold |
|---|---:|---|---|---|---:|
| 0 | 303 | (4;2,3,4,8) | (97;1,8,7,8) | 59,102 | 304 |
| 1 | 381 | (31;2,3,7,8) | (97;1,8,7,8) | 75,118 | 382 |

The parity is for the named representative convention, not simply D/105. The odd-sector row independently reproduces [Weil's sharp common cutoff](https://github.com/eliottcassidy2000/math/blob/d0f614e0a20ed45ad488b25de9ca5d76b4d76b80/research/weil-gilbreath-cap-nine-sharp-affine-transfer-thresholds.md); the even sector stabilizes 78 displacement units earlier. In both exceptional rows the first transition gains 43, not 44, because the shorter path has one extra cell over the affine value. By [Euclid's eventual theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/a753ca29c86711704c24765b7a229fb368fd6509/abstract-concepts/gilbreath-depth-four-exact-two-lap-transfer.md), verification through D=2069 suffices for the exact transfer at all larger D. Since +210 keeps the named wrap bit, these also give the sharp cutoffs for the corresponding eventual affine formulas. They concern unconstrained recurrent wheel segments, not actual prime runs.

For completeness, the eventual +105 gain signs independently form Weil's rank-one sign matrix. In a gauge where the first state lexicographically makes the source sign positive, the source has 89 positive and 73 negative signs and the sink has 63 positive and 99 negative signs. In this convention, starting at even wrap gives +23 at 12,834 ordered pairs and +21 at 13,410. Neither endpoint sign is an affine binary function of the separate parities of its residue and four gap magnitudes (all 64 affine functions fail). This cautions against replacing the named phase by a naive even–odd register.

## Displacement dynamic program

Build exactly the four-gap state graph in [Littlewood's code](https://github.com/eliottcassidy2000/math/blob/47e8879133a42d6409b46f619c0ea5b55ac3d035/research/littlewood-gilbreath-depth-four-five-sharp-large-prime-amplitudes.md). Equivalently take forward–backward reachability from the state (1;8,4,3,2), intersect, and sort the resulting 162 states by their codes. For each source, maximize appended cells in increasing displacement up through 2280; unreachable is negative infinity. Here C holds the packed coarse state codes and E[u] lists internal arcs as [target index, displacement].

```js
const n=C.length,N=2280,fail=[-1,-1],r=u=>Math.floor(C[u]/10000);
const a=[],b=[],evidence=[];let compatible=0,plus23=0;
for(let s=0;s<n;s++){
  const L=new Int16Array((N+1)*n);
  L.fill(-16384); L[s]=0;
  for(let d=0;d<=N;d++) for(let u=0;u<n;u++){
    const z=L[d*n+u]; if(z<0)continue;
    for(const [v,h] of E[u]) if(d+h<=N)
      L[(d+h)*n+v]=Math.max(L[(d+h)*n+v],z+1);
  }
  for(let d=0;d<2070;d++) for(let v=0;v<n;v++){
    if((r(s)+d)%105!==r(v))continue;
    compatible++;
    const x=L[d*n+v],y=L[(d+210)*n+v],p=Math.floor((r(s)+d)/105)%2;
    if((x<0&&y<0)||(x>=0&&y===x+44))continue;
    if(d>fail[p]) { fail[p]=d; evidence[p]=[C[s],C[v],x,y]; }
  }
  for(let v=0;v<n;v++){
    const d=420+r(v)-r(s),sgn=L[(d+105)*n+v]-L[d*n+v]-22;
    if(Math.abs(sgn)!==1)throw Error("sign");
    if(s===0)b[v]=sgn;if(v===0)a[s]=sgn*b[0];
    if(sgn!==a[s]*b[v])throw Error("factorization");
    plus23+=sgn===1;
  }
}
const expected=[[42348,971878,59,102],[312378,971878,75,118]];
if(String(fail)!=="303,381"||String(evidence)!==String(expected)||
   compatible!==517449||plus23!==12834||
   a.filter(x=>x>0).length!==89||b.filter(x=>x>0).length!==63)throw Error("census");
```
