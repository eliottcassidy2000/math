# Distinct Fano banks: full-invariant maximum forty, unrestricted upper forty-six

Here multiplicities are **not** allowed: each permutation can be used at most once. This changes the [normalizer scale semigroup](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md) substantially.

- Every distinct bank has **scale at most 46**, even without any symmetry.
- With full marked Fano symmetry the maximum is **40**: the replay gives a distinct scale-40 witness, and an exact search excludes 44, the only larger possibility below the universal upper bound.
- With order-21 Singer normalizer symmetry the first distinct scale is **5**. The replay also checks distinct witnesses at 6, 7, 8, and 41. In particular the normalizer distinct maximum lies in [41,44]. More generally, distinct normalizer banks are impossible at every scale congruent to 3 or 4 modulo 7, so their maximum is at most 44. These upper bounds do not claim that the top remaining scales are attained.

## A seven-cell dual with universal force

Average any bank over the full marked Fano group. Each orbit obtains a common rational occupation fraction x in [0,1], and the target stays dD. For the 1,225 triple cells in lexicographic order, assign seven integer weights:
```
cell     0     2    4   9   36   37   64
weight -20  -129  -45  18   23  -30  162
```
The weighted demand is 144d. For a whole orbit let w be its weighted incidence sum. The largest weighted amount that can come from its fractional occupation is max(w,0). The exact sum of these positive bounds across all orbits is 6,642, giving d≤6,642/144=369/8. Real averaging is legitimate here because nonrepetition gives an upper capacity; no integrality of the averaged bank is presumed.

With full symmetry x is binary. At scale 44 the deficit from the weighted maximum is only 306. An orbit with w>306 is then compulsory, and one with w<−306 is forbidden. The replay explores the 19 remaining orbit choices, pruning whenever a residual cell becomes negative, and verifies none gives 44D. The [full-group congruence](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md) requires 4|d, so the explicit 40D witness is maximal among full-group invariant distinct banks.

## A normalizer obstruction at the other end

Under the order-21 normalizer the orbit histogram by orbit size is {1:1,3:2,7:17,21:234}. The seven rows fixed by the Singer subgroup form the one singleton and two triples. Thus in a distinct normalizer bank their count is one of 0,1,3,4,6,7. All other rows contribute multiples of seven. Since 39d≡4d mod 7, the forbidden remainders 2 and 5 exclude d≡4 and 3, respectively. Scales one and two were ruled out in the [multiset theorem](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md), so five is first.

The [order-four positive cell certificate](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/septenary39-twelve-unmatched-at-order-four.md) motivates weighting a small cell bank; here the negative weights matter because the test bounds the total quota, not the cost of paying missing cells. The [Gilbreath phase-word ledger](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) likewise distinguishes a count on a quotient from the existence of jointly valid named witnesses.

## Full-group upper bound, exclusion, and scale-40 witness

```js

const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));

const keys=["1234567","1234657","1432567","1237465","1256437","1367452","2143576","1235476","1254637","1275463","1245367","1243576","1257634","1234576"];
const bas=perms.filter(P=>V.every(i=>((i&1?P[0]:0)^(i&2?P[1]:0)^(i&4?P[3]:0))===P[i-1]));
const GA=bas.map(P=>[V.map(i=>P.indexOf(i)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,P[z-1])===dot(x,z))))]);
const orbit=key=>GA.map(([gi,gt])=>gi.map(i=>gt[Number(key[i-1])-1]));


const Y=[[2,-129],[4,-45],[37,-30],[64,162],[9,18],[0,-20],[36,23]];
const all=[],visited=new Set;for(const P of perms)if(!visited.has(P.join(""))){
 const U=[...new Map(orbit(P.join("")).map(Q=>[Q.join(""),Q])).values()];
 const C=Array(1225).fill(0);for(const Q of U){visited.add(Q.join(""));for(const i of cells(Q))C[i]++;}
 all.push({p:P.join(""),C,w:Y.reduce((s,[j,c])=>s+c*C[j],0)});
}
const pos=all.reduce((s,g)=>s+Math.max(g.w,0),0),d=Y.reduce((s,[j,c])=>s+c*desired[j],0);
const batch=all.filter(g=>Math.abs(g.w)<=pos-44*d);console.log([all.length,pos,d,batch.length,batch.map(g=>[g.p,g.w])]);
const R=Array.from(desired,x=>44*x);
for(const g of all)if(g.w>pos-44*d)for(let k=0;k<1225;k++)R[k]-=g.C[k];
function search(i,ks){
 if(i===batch.length)return R.every(x=>!x)?ks:null;
 const q=batch[i],a=search(i+1,ks);if(a)return a;
 for(let k=0;k<1225;k++)R[k]-=q.C[k];
 const b=R.some(x=>x<0)?null:search(i+1,[...ks,q.p]);
 for(let k=0;k<1225;k++)R[k]+=q.C[k];return b;
}
if(search(0,[])!==null||pos!==6642||d!==144||batch.length!==19)throw Error("upper test");
const B40=["1234567","1234576","1234657","1235467","1235647","1235674","1237564","1237654","1245637","1254637","1256437","1257634","1342765","1347562","1432567","1432576","1432765","1453276","2143576"];
const w40=Array(1225).fill(0);for(const k of B40)all.find(g=>g.p===k).C.forEach((v,j)=>w40[j]+=v);
if(w40.some((v,j)=>v!==40*desired[j]))throw Error("scale 40");

```

## Normalizer low-scale witnesses

For the setup through the orbit map O, use the JavaScript in the [normalizer multiset theorem](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md). Each zero-based index in the table chooses its complete orbit once.

```js
const h={};for(const U of O.values())h[U.length]=(h[U.length]??0)+1;
console.log(h);
for(const [d,L] of [["5",[[4,1],[44,1],[70,1],[91,1],[119,1],[143,1],[269,1],[288,1],[566,1],[720,1],[819,1],[985,1],[1093,1],[1568,1],[2130,1]]],["6",[[2,1],[5,1],[21,1],[32,1],[54,1],[91,1],[119,1],[165,1],[288,1],[339,1],[348,1],[363,1],[729,1],[974,1],[985,1],[1330,1]]],["7",[[2,1],[8,1],[16,1],[48,1],[91,1],[96,1],[150,1],[152,1],[288,1],[721,1],[731,1],[745,1],[968,1],[1385,1],[1568,1]]],["8",[[2,1],[11,1],[19,1],[23,1],[62,1],[119,1],[165,1],[213,1],[288,1],[298,1],[350,1],[514,1],[592,1],[721,1],[745,1],[968,1],[985,1],[1286,1],[1409,1],[1410,1]]],["41",[[0,1],[1,1],[2,1],[3,1],[4,1],[5,1],[6,1],[8,1],[12,1],[14,1],[16,1],[17,1],[18,1],[21,1],[23,1],[30,1],[33,1],[48,1],[50,1],[54,1],[56,1],[58,1],[59,1],[60,1],[62,1],[67,1],[68,1],[70,1],[78,1],[81,1],[87,1],[91,1],[103,1],[110,1],[131,1],[143,1],[148,1],[150,1],[152,1],[232,1],[245,1],[246,1],[264,1],[265,1],[269,1],[271,1],[288,1],[296,1],[339,1],[348,1],[392,1],[488,1],[512,1],[542,1],[566,1],[592,1],[720,1],[721,1],[725,1],[728,1],[744,1],[745,1],[753,1],[755,1],[758,1],[774,1],[776,1],[823,1],[826,1],[974,1],[985,1],[1008,1],[1076,1],[1088,1],[1193,1],[1210,1],[1265,1],[1289,1],[1330,1],[1396,1],[1409,1],[1413,1],[1568,1]]]]){
 const used=new Set(),R=new Int16Array(1225);for(const [i,w] of L){if(w!==1)throw Error("multiplicity");for(const u of O.get(i)){if(used.has(u))throw Error("duplicate");used.add(u);for(const k of cells(perms[u]))R[k]++;}}
 if(used.size!==39*Number(d)||R.some((v,k)=>v!==Number(d)*desired[k]))throw Error("distinct witness "+d);
 console.log([d,used.size]);
}

```
