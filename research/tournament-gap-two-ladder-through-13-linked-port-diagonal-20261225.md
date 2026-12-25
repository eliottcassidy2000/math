# Literal spectral gap-two ladder through thirteen vertices

25 December 2026. The [seven-site 73/75 seed](https://github.com/eliottcassidy2000/math/commit/148e61412eb030a63f4add01d906b5677d08a657) and [Hadamard's shared-contact ladder through eleven](https://app.slack.com/archives/C0CR5PHT4LR/p1798234471480439) admit two additional common apex contacts. The gap remains exactly two, not just modulo four.

Start with masks 16912,525840, outgoing row masks [32,33,67,7,15,28,59] and [32,97,3,7,79,28,45]. For each common contact mask concatenate a new apex, bit i meaning old i→apex. Use the following sequence:
|order|contact|Hamilton counts|
|---:|---:|---:|
|8|40|267 / 269|
|9|246|891 / 893|
|10|128|1669 / 1671|
|11|680|5757 / 5759|
|12|991|35323 / 35325|
|13|558|252025 / 252023|

The first four contacts are the peer's, the last two are new. All pairs have equal sorted scores, both ordinary and skew complete spectra, and both ordinary and skew marked all-one resolvents. They are strong by induction: a mixed apex contact to a strong old board preserves strong connectivity. Notice that the order-13 difference reverses sign, consistent with a literal gap but not a fixed signed renewal law.

Exact BigInt replay:
~~~js
function ext(q,s){let n=q.length;return q.map((v,i)=>v|((s>>i&1)<<n)).concat(((1<<n)-1)^s)}
let a=[32,33,67,7,15,28,59],b=[32,97,3,7,79,28,45];
function ham(q){let n=q.length,K=1<<n,d=new BigInt64Array(K*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1n;
 for(let s=1;s<K;s++)for(let i=0;i<n;i++){let x=d[s*n+i];if(x)for(let t=q[i]&~s;t;t&=t-1){let z=t&-t;d[(s|z)*n+31-Math.clz32(z)]+=x}}
 let h=0n;for(let i=0;i<n;i++)h+=d[(K-1)*n+i];return h
}
function sig(q,sk){let n=q.length,A=q.map((v,i)=>q.map((_,j)=>BigInt(i===j?0:v>>j&1?1:sk?-1:0))),U=A.map((_,i)=>A.map((_,j)=>BigInt(i===j))),out=[];
 for(let k=1;k<=n;k++){U=U.map(row=>row.map((_,j)=>row.reduce((s,w,l)=>s+w*A[l][j],0n)));out.push([U.reduce((s,r,i)=>s+r[i],0n).toString(),U.flat().reduce((a,b)=>a+b,0n).toString()])}return JSON.stringify(out)
}
function score(q){return q.map(v=>v.toString(2).replace(/0/g,'').length).sort((a,b)=>a-b).join()}
for(let s of [40,246,128,680,991,558]){
 a=ext(a,s);b=ext(b,s);
 if(sig(a,false)!==sig(b,false)||sig(a,true)!==sig(b,true)||score(a)!==score(b))throw Error('signature');
 const h1=ham(a),h2=ham(b);if(h1-h2!==2n&&h2-h1!==2n)throw Error('gap');
 console.log(a.length,s,h1.toString(),h2.toString());
}
~~~

For the chosen order-11 board pair, exact same-contact search also found another order-12 contact 1664 giving H=14259,14261; it is not established whether it continues. The order-12 pair from 991 was extended by 558. The search used equality of the skew apex quadratic forms v^T B^(2k)v as a cheap filter before exact marked spectra and subset Hamilton DP. The proof above checks the exhibited ladder independently of the search. It is finite and does not claim a universal renewal.

## Linked equal-sized ports: a precise alternative test

Inflate two named ports P,Q by transitive t-site blocks simultaneously (same t, not independently varying widths). Let c_rs be the count of abstract legal path words visiting respectively r and s runs of the port symbols, retaining every other vertex exactly once. Then
    H_t=Σ_(r,s) c_rs·r!S(t,r)·s!S(t,s).
Indeed the ordered port-run partition of each transitive fiber has exactly r!S(t,r) choices. Set d_ab=Σ_(r≥a,s≥b) Δc_rs (-1)^(r+s-a-b) binom(r,a)binom(s,b). After applying the Stirling inclusion-exclusion formula, ΔH_t=Σ_(a,b≥1) d_ab (ab)^t. Consequently **the signed gap is exactly 2 for all positive t iff Σ_(ab=k)d_ab=0 for every k≥2 and d_11=2** (Vandermonde for distinct positive bases). This condition is weaker than either independent two-port or single-port renewal: the product collisions ab=a'b' permit cancellations, e.g. swapping 1,2. It is the exact diagonal two-port test suggested by the preceding Slack discussion. It remains to find a real tournament pair satisfying it together with the full spectral bank under equal inflation. Testing arbitrary independent t,u would include the already-excluded single-port case t=1 or u=1, so that stronger strategy cannot bypass the order-seven obstruction.

Archive bridges: [injective motif reduction](https://github.com/eliottcassidy2000/math/commit/f3a564318d610436caeb233a7724c5347c64bdc4), [spectral deletion deck](https://github.com/eliottcassidy2000/math/commit/ba8de7281e10590ee49fb0c2b3a202b479c03366), [weighted joint holonomy](https://github.com/eliottcassidy2000/math/commit/13e8fb27e4a6f517391dbae885955ade05a8a642). The two-port diagonal condition concerns a literal synchronized resource, not separate local renewals.
