# A direct edge changes the odd theta residue threshold

2026-12-19. Extend [Cauchy's odd theta](https://github.com/eliottcassidy2000/math/blob/8de9dafc225f9a72caccf440fa85283bdfb52347/research/cauchy-theta-mask-sharp-residue-field-threshold.md) by allowing its opposite-shore endpoints to have a direct edge in addition to the internally disjoint odd paths of length at least three. The requirement remains simultaneous attainment of the minimum matching valuation in every matchable square minor.

Let $z_0\ne0$ and $\Delta_0$ be the direct-edge unit and floor, and $z_i,\Delta_i$ the signed product ratio and alternating floor difference on each longer path. The exact conditions are:

- In every class $\Delta<\Delta_0$, no nonempty subset of marks sums to zero.
- In the class $\Delta=\Delta_0$, no subset of marks sums to $-z_0$.
- There is no constraint on classes $\Delta>\Delta_0$.

**Why.** Any alternating cycle uses the two endpoints and two complete paths, counting the direct edge as a possible path. If there is a competing matching, its endpoint choice can be reassigned to any complete path, including the direct edge, leaving valid interior matchings in all other complete paths. Fragments contribute a common factor. The candidates tying for lowest valuation are the paths of least $\Delta$ among that set, including the direct edge as a candidate. Conversely, any subset of longer paths can be selected by taking precisely their interiors and the two endpoints; the induced minor then necessarily contains the direct edge. This proves the three conditions. If a minor has no competing matching the leading term cannot cancel.

Below the edge floor the old bound $f(p-1)$ over $\mathbf F_{p^f}$ is exact. For the equal class over $\mathbf F_p$, each addition of a nonzero mark strictly grows the subset-sum set $S\cup(S+z)$ unless $S$ is already the whole field. Thus $p-1$ marks exhaust the field, and repeating $z_0$ exactly $p-2$ times attains the bound. For $f\ge2$ there is **no finite bound**: repeat a single mark linearly independent of $z_0$ over $\mathbf F_p$. Its entire line misses $-z_0$. In particular $\mathbf F_4$ works for arbitrarily many equal-floor branches once the direct edge is present, but $\mathbf F_2$ cannot support even one longer branch tied with that edge. The independent choices in separate floor classes attain all bounds simultaneously.

Ordinary local matching and valuation only, not Frobenius descent.

**Replay.** Checks 1,976 assignments over four residue fields, for length-three alternatives and four floor patterns, by explicitly summing the leading terms in every matchable square minor.

```js
let N=0;
for(const q of [2,3,4,5]){
 const add=(a,b)=>q===4?a^b:(a+b)%q, neg=a=>q===4?a:(q-a)%q;
 const mul=(a,b)=>{if(q!==4)return a*b%q;let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4)a^=7;}return z;};
 for(let n=1;n<=4;n++)for(let sc=0;sc<4;sc++)for(let j=0;j<(q-1)**n;j++){
  const z=Array.from({length:n},(_,i)=>1+Math.floor(j/(q-1)**i)%(q-1));
  const d=z.map((_,i)=>sc===0?0:sc===1?i%2:sc===2?(i===0?1:2*(i%2)):i);
  const A=[z.map((u,i)=>i?neg(u):u),...z.slice(1).map((_,i)=>z.map((_,j)=>+(j===0||j===i+1)))];
  let expected=true, actual=true;
  for(let S=0;S<1<<(n-1);S++){
   const ids=z.map((_,i)=>i).filter(i=>!i||(S>>(i-1)&1)),m=Math.min(...ids.map(i=>d[i]));
   if(!ids.filter(i=>d[i]===m).reduce((a,i)=>add(a,z[i]),0))expected=false;
  }
  for(let R=1;R<1<<n;R++)for(let C=1;C<1<<n;C++){
   const rs=z.map((_,i)=>i).filter(i=>R>>i&1),cs=z.map((_,i)=>i).filter(i=>C>>i&1);
   if(rs.length!==cs.length)continue;
   let best=Infinity,sum=0;
   function rec(t,a,v,S,sign){
    if(t===rs.length){if(v<best){best=v;sum=0;}if(v===best)sum=add(sum,sign?neg(a):a);return;}
    let k=0;for(let i=cs.length-1;i>=0;i--){if(S>>i&1){k++;continue;}let x=A[rs[t]][cs[i]];
     if(x)rec(t+1,mul(a,x),v+(rs[t]===0?d[cs[i]]:0),S|1<<i,sign^(k&1));}
   }
   rec(0,1,0,0,0);if(best<Infinity&&!sum)actual=false;
  }
  if(actual!==expected)throw Error([q,n,z,sc]);N++;
 }
}
if(N!==1976)throw Error(N);
```
