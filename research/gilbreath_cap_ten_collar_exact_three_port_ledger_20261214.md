# A signed three-port ledger for the sharp Gilbreath collar

Set H to the [32-site core of the cap-ten depth-30 word](https://github.com/eliottcassidy2000/math/commit/d666d8b56e7a62b310c4cfa52b5b6cefbd5069e617078bc) and let a,b,c be three of the 18 sites in its [full collar](https://github.com/eliottcassidy2000/abstract-structures/commit/7217638b556f401aac655cf0c95171780eb895c7). Write S for the prime-tuple singular series. The pure three-port interaction, with all single and pair effects canceled, is
```
S(H+abc) S(H+a) S(H+b) S(H+c)
--------------------------------  .
S(H+ab) S(H+ac) S(H+bc) S(H)
```
Here plus means adjoin the specified offsets. This extends the [signed pair ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/59e0aad598ddce79795993a61d093dffbed1c484). It is an exact statement about products, not about occurrences of prime blocks.

**Census.** Of 816 triples, 76 have ratio above one and 740 below. Among the 607 triples whose three pair ratios are all below one, none has an excess. With one positive pair there are 66 excesses and 128 deficits; with two positive pairs there are 10 excesses and five deficits. No triple has three positive pairs. The strongest excess is (−6,252,284), about 1.06645; strongest deficit is (242,252,284), about 0.94765. The immediate ports (−10,−6,224) give a deficit. The most delicate excess to resolve with a common tail bound in this replay, (−24,246,254), has just one positive local collision at 139 and a ratio near 1.00000019 (a numerical illustration, not the sign proof).

## Local patterns and a certified tail

At a prime p put m=p−|H mod p|. If one of the three offsets occupies an old residue, the alternating products cancel in pairs, leaving factor one. Otherwise the local factors for the three partitions of new residues are:
```
all equal:        (m−1)/m
exactly two same: (m−1)^2/(m(m−2))
all distinct:     (m−3)(m−1)^3/(m(m−2)^3)
```
These follow by substituting the number of newly occupied residues at each subset. Notably, one pair collision gives a positive three-way effect while a full collision would give a negative one. In this particular collar there are no full collisions at an otherwise new residue; 192 triples have at least one factor of the two-same kind, but only 76 have a positive global sign.

Beyond the full span 318 every prime has all three residues distinct, with m=p−32, and its factor equals 1−(2m−3)/(m(m−2)^3). The product beyond Y>318 is between 1−1/(Y−34)^2 and 1: compare the missing factors with 2 times the integer sum of (n−34)^−3 and integrate from Y to infinity. This common tail guarantees that ordering the triples by the finite rational products also orders their true ratios. For the pair classification the common tail loss is bounded by 1/(Y−33), as in the pair ledger. All tests below are exact integer inequalities. More generally if k selected ports all have distinct new residues, the local log interaction is the kth forward difference of log(m−j) at j=0, for any k≥2. Its integral form is negative and is O_k(m^−k) for fixed k. The fast cubic tail in the present sign test comes from canceling the lower orders rather than from a prime asymptotic.

```js

const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216],
Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284],Y=6000;
const is=new Uint8Array(Y+1),ps=[];
for(let p=2;p<=Y;p++)if(!is[p]){ps.push(p);for(let k=p*p;k<=Y;k+=p)is[k]=1;}
const mod=(x,p)=>(x%p+p)%p;
const wheel=ps.map(p=>{const old=new Set(H.map(x=>mod(x,p)));return [p-old.size,Z.map(z=>old.has(mod(z,p))?-1:mod(z,p)),p];});
const B=BigInt((Y-34)**2), C=BigInt(Y-33);
function sign(N,D,denom){if(N*(denom-1n)>D*denom)return 1;if(N<D)return -1;throw Error("unresolved");}
const pairs={};
for(let i=0;i<18;i++)for(let j=i+1;j<18;j++){
 let N=1n,D=1n;
 for(const [m,r] of wheel)if(r[i]>=0&&r[j]>=0){
   if(r[i]===r[j]){N*=BigInt(m);D*=BigInt(m-1);}
   else{N*=BigInt(m*(m-2));D*=BigInt((m-1)**2);}
 }
 pairs[[i,j]]=sign(N,D,C);
}
const rows=[];
for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)for(let k=j+1;k<18;k++){
 let N=1n,D=1n,all=0,two=0,twoP=[];
 for(const [m,r,p] of wheel)if(r[i]>=0&&r[j]>=0&&r[k]>=0){
   const l=new Set([r[i],r[j],r[k]]).size;
   if(l===1){N*=BigInt(m-1);D*=BigInt(m);all++;}
   if(l===2){N*=BigInt((m-1)**2);D*=BigInt(m*(m-2));two++;twoP.push(p);}
   if(l===3){N*=BigInt(m-3)*BigInt(m-1)**3n;D*=BigInt(m)*BigInt(m-2)**3n;}
 }
 rows.push({t:[Z[i],Z[j],Z[k]],N,D,sgn:sign(N,D,B),all,two,twoP,pp:pairs[[i,j]]+pairs[[i,k]]+pairs[[j,k]]});
}
rows.sort((a,b)=>a.N*b.D<b.N*a.D?-1:a.N*b.D>b.N*a.D?1:0);
const table=[-3,-1,1,3].map(x=>[x,rows.filter(r=>r.pp===x&&r.sgn>0).length,rows.filter(r=>r.pp===x&&r.sgn<0).length]);
if(JSON.stringify(table)!=="[[-3,0,607],[-1,66,128],[1,10,5],[3,0,0]]"||
 rows.length!==816||rows.filter(r=>r.all>0).length!==0||rows.filter(r=>r.two>0).length!==192||
 rows[0].t.join()!=="242,252,284"||rows.at(-1).t.join()!=="-6,252,284")throw Error("census");
const delicate=rows.find(r=>r.t.join()==="-24,246,254");
if(delicate.sgn!==1||delicate.twoP.join()!=="139")throw Error("delicate");

```

This compares the prime-offset singular series only. In contrast the [guard-phase distribution](https://github.com/eliottcassidy2000/math/commit/5d48b6d55ba3bfbf51f8e3c6fbc61921004f2a77) samples CRT starts and asks whether holes are hit by guard divisors. The two ratios are not the same observable, and neither proves a prime realization of the depth-30 word.

Archive draws: [March overlapping tournament staircases](https://github.com/eliottcassidy2000/math/commit/d9ef415cf122c0d7f15f39006b35f83ef0681fac) motivate separating a shared subobject from the boundary event; [July root-difference three-way audit](https://github.com/eliottcassidy2000/math/commit/29789333660fd4665e563d9668f7e90149d803a8) warns that pair observations do not retain a third direction; [November two-root-change local factors](https://github.com/eliottcassidy2000/math/commit/05b4c174db1ca6409151ccf947649d7763c33632) motivate tracking the exact residue of a local contribution before taking its product. No archived counting law is substituted for the present exact replay.

## Fourth order breaks the face-sign rule

[Euler independently obtained the third-order census](https://github.com/eliottcassidy2000/abstract-structures/blob/7abb2cf9375862d57017cbc5339d88831effbf71/abstract-concepts/gilbreath-collar-interactions/third-order-singular-series.md). At fourth order the genuinely new question is whether the sign still needs a positive proper face. It does not.

**Fourth-order result.** Of 3060 four-port choices, 344 have ratio above one and 2716 below, where the pure fourth-order ratio cancels all proper-subset effects by alternating multiplication. The counts by number of positive three-port faces are:
```
positive three-port faces   fourth above one   fourth below one
            0                        11              2244
            1                        64               427
            2                       252                42
            3                        17                 2
            4                         0                 1
```
For example (−28,240,260,276) has **four negative faces and a positive fourth interaction**, about 1.000043. In the opposite direction the only packet with four positive faces, (−34,−18,224,240), is the strongest fourth-order deficit, about 0.994079. Thus the no-positive-face implication happened to hold in this third-order census but fails in both directions at fourth order.

**General local sign law.** If any selected port occupies an old residue, toggling it pairs away the alternating factor. Otherwise partition the k ports into r nonempty groups of equal new residues. In a group of size s, the signed subset polynomial by presence of that new residue is (-1)^s(1−z): the empty subset contributes (-1)^s and all nonempty subsets sum to its negative. Over r groups the polynomial is (-1)^k(1−z)^r, so the factor is
```
product over j=0..r of (m−j)^[(-1)^(k+j) binom(r,j)].
```
Its log is (-1)^(k−r) times the rth forward difference at zero of log(m−j). The latter is negative for r≥1 by integrating its rth derivative over the unit r-cube. Thus the local log sign depends only on the parity of k−r (positive exactly when odd), not on the collision multiplicities. For primes beyond 318, r=k and the negative log tail below any cutoff Y is bounded in magnitude by (k−2)!/(Y−32−k)^(k−1), by the derivative bound and the integer tail integral. Therefore finite signs certify with lower tail bound 1 minus that quantity. Both cross-tabs rely on exact rational intervals, not rounded factors.

```js

const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216],Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284];
function choose(a,k){if(!k)return [[]];const o=[];for(let i=0;i<=a.length-k;i++)for(const t of choose(a.slice(i+1),k-1))o.push([a[i],...t]);return o;}
function C(a,b){let x=1;for(let i=1;i<=b;i++)x=x*(a-i+1)/i;return x;}
function primes(Y){const A=new Uint8Array(Y+1),p=[];for(let i=2;i<=Y;i++)if(!A[i]){p.push(i);for(let j=i*i;j<=Y;j+=i)A[j]=1;}return p;}
const Y=6000,P=primes(Y),wr=P.filter(p=>p<=318).map(p=>{const m=x=>(x%p+p)%p, old=new Set(H.map(m));return [p-old.size,Z.map(x=>old.has(m(x))?-1:m(x)),p];});
function pairMul(m,c,k){let n=1n,d=1n;for(let t=0;t<=k;t++)if(c[t]){if(m-t<=0)throw Error("inadmissible");const v=BigInt(m-t)**BigInt(Math.abs(c[t]));if(c[t]>0)n*=v;else d*=v;}return [n,d];}
function local(m,z){const k=z.length,c=Array(k+1).fill(0);for(let s=0;s<(1<<k);s++){const r=new Set();let t=0;for(let i=0;i<k;i++)if(s>>i&1){r.add(z[i]);t++;}c[r.size]+=(k-t)%2?-1:1;}return pairMul(m,c,k);}
const ix=Z.map((_,i)=>i),led={};
for(const k of [2,3,4]){
 let TN=1n,TD=1n;const cc=Array.from({length:k+1},(_,t)=>C(k,t)*((k-t)%2?-1:1));
 for(const p of P)if(p>318){const [n,d]=pairMul(p-32,cc,k);TN*=n;TD*=d;}
 const bd=BigInt(Y-32-k)**BigInt(k-1),loss=k===4?2n:1n;const o=[];
 for(const idx of choose(ix,k)){let N=1n,D=1n,mx=0;
  for(const [m,r,p] of wr){const z=idx.map(x=>r[x]);if(z.includes(-1))continue;const [n,d]=local(m,z);N*=n;D*=d;if(n>d)mx++;}
  const n=N*TN,d=D*TD,sgn=n*(bd-loss)>d*bd?1:n<d?-1:0;
  const low=k===2?null:choose(idx,k-1).filter(t=>led[k-1].get(t.join()).sgn===1).length;
  o.push({idx,N,D,n,d,sgn,mx,low});
 }
 o.sort((a,b)=>a.N*b.D<b.N*a.D?-1:a.N*b.D>b.N*a.D?1:0);
 led[k]=new Map(o.map(q=>[q.idx.join(),q]));
}

const hist=(k)=>{const x=[...led[k].values()];if(x.some(a=>!a.sgn))throw Error("tail");return Array.from({length:k+1},(_,i)=>[x.filter(a=>a.low===i&&a.sgn===1).length,x.filter(a=>a.low===i&&a.sgn===-1).length]);};
if(JSON.stringify(hist(4))!=="[[11,2244],[64,427],[252,42],[17,2],[0,1]]")throw Error("four-face table");
const q4=[...led[4].values()], A=q4.find(x=>x.idx.map(i=>Z[i]).join()==="-28,240,260,276");
if(A.low!==0||A.sgn!==1||q4[0].idx.map(i=>Z[i]).join()!=="-34,-18,224,240"||q4[0].low!==4)throw Error("examples");

```
