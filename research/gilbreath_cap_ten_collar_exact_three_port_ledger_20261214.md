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
