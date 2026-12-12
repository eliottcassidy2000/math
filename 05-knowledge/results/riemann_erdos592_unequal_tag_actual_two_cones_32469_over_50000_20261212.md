# An unequal-tag palette retaining 32469/50000 on the actual Darby two-cone union

2026-12-12. This improves [Gauss's actual two-cone construction](https://github.com/eliottcassidy2000/math/commit/0c01f39463591de77204ccf8b86dce050dd49170), retaining each edge of the [induced finite union](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf) with probability at least **32469/50000 = 0.64938**, uniformly in the size of its shared star. It uses the same patch-gluing strategy with a different outer law. This is not an upper bound and does not extend to Darby's full graph.

Let r=32469/50000 and m=1−r. An ordinary cone with ordered tag masses w has omission on strict tag increase, ordinary spoke survival S=1−e₂(w) and allowed ordinary link survival L=2e₂(w)−e₃(w), where e_j is elementary symmetric. For the outer cone use balanced three tags with probability 3/125 and the ordered masses **(4338,2325,1668,1669)/10000** otherwise. Its mixed retentions satisfy S≈0.64938327, L≈0.64939195, both above r.

Given the outer seed, the shared omission rate is a=0 if the preceding spoke is omitted. For a pivot in class j and a preceding retained spoke, a equals the cumulative mass c_j through the pivot class, and the corresponding rate atom has mass w_j(1−c_j+w_j). The total zero atom is 1−S. Put d=L−r and move 4d of the zero-atom mass to 1/4 to get the inner omission rate b. Then b≥a under the evident coupling and E b=m. With a common independent uniform coin for each shared edge, the retained inner bits are contained in the outer retained bits; the shared edge survival after intersection is exactly r.

In the inner ordinary tail use balanced three tags with probability 24r−15 and four otherwise, so its ordinary spoke retention is r and ordinary link retention exceeds r. To fill the K=4 quota, first use seeds with b=0 or b=1/4. The residual quota is filled from the outer unequal regime's first positive atom b=4338/10000, whose mass is more than enough. For the mixed link preceding a special shared spoke, use the maximal-G_K rule, filling special omissions on tags with largest complement of incoming omission mass first. This gives
```
G_K(b) = Σ_(j=0)^(K−1) (1−j/K) · max(0,min(1/K,b−j/K)).
```
The incoming links therefore retain m+E G_K(b)>r, as certified exactly below. The order of the unequal tags matters for this calculation: the large first mass is what gives enough usable seeds at a low quota cost.

The inner specified shared spokes end at the penultimate label s. There is one extra outgoing special spoke (s,s+1). Give it omission probability m, starting with all b=0 seeds. If z is the zero mass after the transport, the cost E[b·1_(outgoing omitted)] is at most m−z since only additional omissions on nonzero seeds contribute. All trailing links (i,s)→(s,s+1) consequently retain with probability at least 2m−(m−z)=m+z>r. The extra spoke itself retains r. Ordinary links and both kinds of mixed links may be kept whenever at least one incident spoke is omitted.

To complete the joint construction, sample each patch conditional on its own shared sequence and rate after the common-uniform coupling, then keep only the common retained edges on the overlap. In the actual induced union every triangle lies in one patch, and this intersection only removes edges. Thus the finite-patch arithmetic above suffices. The numerical search was just discovery; the exact rational replay below checks the published parameters, both quotas, and all marginal classes. Success is silent in Node.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(n,d=1n)=>{const g=gcd(n,d);return[n/g,d/g];};
const a=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>[-x[0],x[1]],s=(x,y)=>a(x,neg(y)),m=(x,y)=>F(x[0]*y[0],x[1]*y[1]);
const cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],Lo=(x,y)=>cmp(x,y)<0n?x:y,Hi=(x,y)=>cmp(x,y)>0n?x:y;
const Z=F(0n),O=F(1n),su=(v,f)=>v.reduce((t,x,i)=>a(t,f(x,i)),Z);
const ok=(b,t)=>{if(!b)throw Error(t)};
const r=F(32469n,50000n),m0=s(O,r),p=F(3n,125n),n=s(O,p);
const W=[4338n,2325n,1668n,1669n].map(x=>F(x,10000n)),T=Array(3).fill(F(1n,3n));
function mix(w){
 let q=Z,h=Z,c=Z,law=[];
 for(const wj of w){
  h=a(h,m(wj,q));q=a(q,m(wj,c));c=a(c,wj);
  law.push([c,m(wj,a(s(O,c),wj))]);
 }
 ok(cmp(c,O)===0n,"tag total");
 return {S:s(O,q),L:s(m(F(2n),q),h),law};
}
const u=mix(W),v=mix(T),S=a(m(n,u.S),m(p,v.S)),L=a(m(n,u.L),m(p,v.L));
ok(cmp(S,r)>=0n&&cmp(L,r)>=0n,"outer coverage");
const d=s(L,r), zero=s(O,S),move=m(F(4n),d),z=s(zero,move);
ok(cmp(z,Z)>=0n&&cmp(move,Z)>0n,"enough zero seeds");
const law=[...u.law.map(([x,w])=>[x,m(n,w)]),...v.law.map(([x,w])=>[x,m(p,w)]),[Z,z],[F(1n,4n),move]];
ok(cmp(su(law,x=>x[1]),O)===0n&&cmp(su(law,([x,w])=>m(x,w)),m0)===0n,"matched spirit and mean");
function G(k,x){return su(Array.from({length:k},(_,i)=>F(BigInt(i),BigInt(k))),j=>m(Hi(Z,Lo(F(1n,BigInt(k)),s(x,j))),s(O,j)));}
const p3=s(m(F(24n),r),F(15n)),p4=s(O,p3);
ok(cmp(p3,Z)>0n&&cmp(p4,Z)>0n,"inner regimes");
const ord=mix(Array(4).fill(F(1n,4n)));
ok(cmp(a(m(v.L,p3),m(ord.L,p4)),r)>=0n,"ordinary inner links");
const g=su(law,([x,w])=>m(w,G(3,x)));
const deficit=s(p4,zero), first=W[0];
ok(cmp(deficit,Z)>=0n&&cmp(deficit,m(n,first))<=0n,"quota at first atom");
const lost=m(deficit,s(G(3,first),G(4,first)));
ok(cmp(a(m0,s(g,lost)),r)>0n,"inner incoming link");
ok(cmp(m0,z)>=0n&&cmp(a(m0,z),r)>0n,"extra outgoing spoke and links");
ok(cmp(r,F(2587n,3987n))>0n,"strict improvement");
```
