# Every efficient Golay join schedule has a positive price vector

2026-12-12. Combine [Riemann’s off-center join metric](https://github.com/eliottcassidy2000/math/commit/b0f71328449608952d32eea0879858b7f52f883e), [Euler’s centroid carry metric](https://github.com/eliottcassidy2000/math/commit/24c50a2500c84d30d885aadaef10da63ecfa9e34), and [Heraclitus’s two-cost frontier for the 89 centered targets](https://github.com/eliottcassidy2000/math/commit/f1bfc36949c5611fec4582d681e365a08bc479b1). Retain the number of leaves as a third coordinate and allow all 2,047 nonzero targets. No center adjustment is allowed during a parse.

## Three costs, all states, no depth cutoff

A leaf is one of the eleven centered pair syndromes. At a join of x,y with output z=xy, charge one off-center join when c(z) ≠ 0, and one carry when c(z) ≠ c(x)+c(y) (in F23). Include the root and exclude the empty word. Write triples in order (leaves, off-center joins, carries).

| Pareto triples at a syndrome | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: |
| Number of syndromes | 792 | 847 | 386 | 22 |

There are **3,732** efficient triples. **Every one uniquely minimizes a strictly positive linear price on the three costs**, for weights allowed to depend on target and triple. Uniqueness here is of the triple, not the parenthesization. Every efficient triple uses at most **14** leaves; splitting a centered pair leaf into two equal previous-phase leaves adds any desired further number of leaves without changing either charge.

- Minimum leaves and minimum off-center joins coexist for all 2,047 (Riemann).
- Minimum leaves and minimum carries coexist for 1,287.
- The two join minima coexist for 792, and on all 792 they also coexist with minimum leaves. In particular there is **no** target where extra leaves let the two separately optimized join costs coexist.
- The two four-corner orbits are represented by exponents 479 and 683 in the centered-pair generator chart. At 479 the schedule (9,6,4) is efficient despite losing to (8,6,5) on leaf count and to (8,7,3) on carry count; the fourth corner is (10,9,2). At 683 the four choices are (6,5,3), (6,4,4), (8,7,2), (11,10,1). Neither orbit is one of Euler’s two minimum-carry-three orbits.
- The identity has (11,9,3), (11,7,4), (14,12,2). Counting uninterrupted excursion length, as [Hadamard](https://github.com/eliottcassidy2000/math/commit/c889ad4ab236f1a315e228f62b36688a807ab075) and [Euler](https://github.com/eliottcassidy2000/math/commit/da6846fc256db9f4c8c367f333998a58c20fd5e3) do, is a separate fourth objective, not priced by this theorem.

**Completeness.** Start with the leaf labels (1,0,0). At a join the three costs add plus the two indicated local charges, which depend only on the child states. Dominated labels can therefore be replaced in any larger tree. Process by increasing leaf count. All candidates at a leaf count arrive before that layer starts, since both children are strictly shorter. Accepted labels are realized by construction. The replay separately checks componentwise closure up to dominance at every pair of retained labels. Induction on any finite tree then proves that some retained label dominates its triple; no search cutoff is assumed. The algorithm also terminates abstractly by Dickson’s lemma: infinitely many final incomparable triples at one of finitely many states are impossible.

**Positive prices.** For a retained triple t, form the closed polygon of weights w≥0 with sum(w)=1 and (u−t)·w≥0 for all other retained u. A vertex is the intersection with two independent tight homogeneous planes; compute the normalized cross product using integer signs only. The replay finds a vertex strictly satisfying each individual inequality (not necessarily the same vertex). Their average satisfies all of them strictly, proving the claimed unique minimum for positive weights. This is stronger than the existence of a lexicographic price for some corners.

The number **792** also indexes the July [death-star consecutive-killer core ledger](https://github.com/eliottcassidy2000/math/commit/125b27160c8ca6b7cd95b659c26a7bcb73bea953), and appears as the order-nine prediction in the old [tournament parity dictionary](https://github.com/eliottcassidy2000/math/commit/cb61cb8f018d4bcc66a6f48ad7232fa3a5f8a3c1). These are different carriers, not a bijection. The mechanism worth borrowing from the July [triple-overlap basic-solution calculation](https://github.com/eliottcassidy2000/math/commit/0e7d63f068f1c9c2394bd98805f53398f369523c) is the small vertex certificate: check a few integer normals rather than sample prices.

## The next prime digit of the ±100 clock (independent replay)

The same lift was independently reported by [Hardy](https://github.com/eliottcassidy2000/math/commit/e4f525b06f56a2c90d7f681918ace1e81e349663), who also computed the lifted Smith multiplicities, and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797103984265279), who also tested the alternative repair of the R exponent.

For R=128/125, [Lagrange’s relation](https://github.com/eliottcassidy2000/math/commit/c69e6294f6a9fed9fa04afa9a00e856112ec2e92) is 100=2³R¹⁴ modulo 2047. The same phase fails **at both** prime squares: 2³R¹⁴ is 31 modulo 23² and 3927 modulo 89². But the clock identity up to Frobenius survives every digit. The replacement phase at the first joint lift is
```
100 = 2^10596 R^14 (mod 23^2 89^2).
```
Indeed write the phase as 3+11j. The two squared congruences require j=20 modulo 23 and j=73 modulo 89, so j=963 modulo 2047. More generally 2 has order 11 at each prime and v_p(2^11−1)=1 since 2^11−1=23·89. Thus the powers of 2^11 give every unit of residue 1 at each higher prime power. For 23^a89^b, solve the two independent residue conditions on j modulo 23^(a−1) and 89^(b−1); the joint correction is unique modulo their product and is compatible on reduction. For −100 the same correction works with the explicit minus sign, but that sign cannot be absorbed by doubling (odd local orders). The positive clock has orders 11·23^(a−1) and 22·89^(b−1) locally; the negative clock has orders 22·23^(a−1) and 11·89^(b−1). This follows from the residue orders and the square tests in the replay. It is arithmetic on the unit groups, not a lift of the actual decoder or absolute shtuka.

## Replay

```js
const N=2047,poly=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const zeta=[1];for(let i=0;i<22;i++){let t=zeta.at(-1)<<1;if(t>>11)t^=poly;zeta.push(t);}
const z=zeta[1]^zeta[22];
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>11)a^=poly;}return c;}
const log=Array(2048).fill(-1);for(let i=0,w=1;i<N;i++,w=mul(w,z))log[w]=i;
const zero=Array(N).fill(false),orbit=[];
for(let a=0;a<23;a++){
 if(a===0)zero[log[zeta[a]]]=true;
 for(let b=a+1;b<23;b++){
  if((a+b)%23===0)zero[log[zeta[a]^zeta[b]]]=true;
  for(let c=b+1;c<23;c++)if((a+b+c)%23===0)zero[log[zeta[a]^zeta[b]^zeta[c]]]=true;
 }
}
const leaves=Array.from({length:11},(_,i)=>1<<i);
const pc=n=>{let s=0;while(n){n&=n-1;s++;}return s;};
const add=(x,y)=>(x+y)%N;

const at=Array.from({length:N},()=>-1);
for(let a=0;a<23;a++){
 at[log[zeta[a]]]=a;
 for(let b=a+1;b<23;b++){
  at[log[zeta[a]^zeta[b]]]=(12*(a+b))%23;
  for(let c=b+1;c<23;c++)at[log[zeta[a]^zeta[b]^zeta[c]]]=(8*(a+b+c))%23;
 }
}
const bag=Array.from({length:N},()=>[]), layers=[[],[]],done=[];
function put(s,n,o,c){
 const b=bag[s];
 if(b.some(t=>t.n<=n&&t.o<=o&&t.c<=c))return;
 for(let i=b.length-1;i>=0;i--)if(n<=b[i].n&&o<=b[i].o&&c<=b[i].c){
   if(b[i].final)throw Error("late"); b[i].live=false;b.splice(i,1);
 }
 const t={s,n,o,c,live:true};
 b.push(t);(layers[n]??=[]).push(t);
}
for(const s of leaves)put(s,1,0,0);
let joins=0;
for(let n=1;n<layers.length;n++)for(const x of layers[n]??[])if(x.live){
  x.final=true;done.push(x);
  for(const y of done){
    const s=add(x.s,y.s);
    put(s,n+y.n,x.o+y.o+ +!zero[s],x.c+y.c+ +(at[s]!==((at[x.s]+at[y.s])%23)));
    joins++;
  }
}

function exposed(b,t){
 const a=[[1,0,0],[0,1,0],[0,0,1]].concat(
   b.filter(x=>x!==t).map(x=>[x.n-t.n,x.o-t.o,x.c-t.c]));
 const strict=a.map(()=>false);
 for(let j=0;j<a.length;j++)for(let k=0;k<j;k++){
  const p=a[j],q=a[k],v=[p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]];
  const sign=Math.sign(v[0]+v[1]+v[2]);if(!sign)continue;
  const val=a.map(w=>sign*(w[0]*v[0]+w[1]*v[1]+w[2]*v[2]));
  if(val.every(x=>x>=0))val.forEach((x,i)=>{if(x>0)strict[i]=true});
 }
 return strict.every(Boolean);
}
let cnt=[0,0,0,0],h=[0,0,0,0,0];
for(let s=0;s<N;s++){
 const b=bag[s], [n,o,c]=["n","o","c"].map(k=>Math.min(...b.map(t=>t[k])));
 if(n!==(s?pc(s):11))throw Error("word metric");
 h[b.length]++;
 cnt[0]+=+b.some(t=>t.n===n&&t.o===o); cnt[1]+=+b.some(t=>t.n===n&&t.c===c);
 cnt[2]+=+b.some(t=>t.o===o&&t.c===c); cnt[3]+=+b.some(t=>t.n===n&&t.o===o&&t.c===c);
 if(!b.every(t=>t.live&&t.final&&exposed(b,t)))throw Error("exposure");
}
if(!at.every((a,s)=>a>=0&&(a===0)===zero[s]))throw Error("centroid");
if(h.join()!=="0,792,847,386,22"||cnt.join()!=="2047,1287,792,792"
 ||done.length!==3732||joins!==6965778||Math.max(...done.map(t=>t.n))!==14)throw Error("census");
for(const x of done)for(const y of done){
 const s=add(x.s,y.s), o=x.o+y.o+ +!zero[s],c=x.c+y.c+ +(at[s]!==((at[x.s]+at[y.s])%23));
 if(!bag[s].some(t=>t.n<=x.n+y.n&&t.o<=o&&t.c<=c))throw Error("closure");
}
const reps=[0,1,1151,1008,79,1415,1917,177,1939,479,683];
console.log(h,cnt,reps.map(s=>[s,bag[s].map(t=>[t.n,t.o,t.c])]));

const pow=(x,n,m)=>{let a=1n;for(;n;n>>=1n,x=x*x%m)if(n&1n)a=a*x%m;return a;};
for(const [p,b,j,ep] of [[23n,31n,20n,8n],[89n,3927n,73n,20n]]){
 const m=p*p,R=128n*pow(125n,p*(p-1n)-1n,m)%m;
 if(8n*pow(R,14n,m)%m!==b||b%p!==100n%p||b===100n%m
 ||b*pow(2n,11n*j,m)%m!==100n%m||963n%p!==j
 ||pow(2n,10596n,m)*pow(R,14n,m)%m!==100n%m)throw Error("clock");
 const sign=p===23n?1n:-1n,a=(sign*100n+m)%m;
 if(pow(a,11n,p)!==1n||a%p===1n||pow(a,11n,m)===1n)throw Error("signed order");
 const hp=p===23n?11n:22n;
 if((pow(100n,hp,m)-1n)/p!==ep)throw Error("valuation");
}

```
