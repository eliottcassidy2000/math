# Sharp five-probe additive exclusion for every minimum period-240 Brier class

Combine the [full minimum-inventory census](./brier240-global-minimum-inventory-exact-coefficient-height.md) with [Gauss's additive exception separation](./gauss-brier18-no-auxiliary-obstinate.md). It suffices to use the one common odd guard product W=1486716435183907928430106078430361451303185 and not the list of 3,317,760 coefficients.

For any Brier coefficient in this inventory, k*2^{-m}±1 is covered modulo the guard product, hence so is k±2^m. Since k exceeds every guard, the only possible prime equality is |k−2^m|=p for one of the 18 guards. The candidate residue set E={2^m±p mod W} has 8570 elements, of which only **2082** are units. Directly calculate the guard hits for these 2082 residues. Independently matching [Euler's all-minimum-cover separation](./euler-brier240-all-minimum-covers-obstinate.md), none covers the 480 signed phases: the minimum number of missing signed cells is **48**, attained exactly at the two residues
```
4294968617 = 2^32 + 1321
1486376152816986989966642703822933978060602 = 2^152 + 1321 mod W.
```
Both miss 30 minus phases and 18 plus phases. Thus EVERY one of the minimum 18-guard period-240 classes gives two-sided obstinate Brier numbers, and every class contains infinitely many prime coefficients by Dirichlet. In particular the coefficient minimum from the full phase census also has the additive exclusion, not merely the multiplicative cover.

## Exact five-probe distinction from the additive exception bank

Use two kinds of yes/no probes after the unit test:
1. active guard p: does k mod p belong to the signed power-of-two subgroup?
2. named signed epoch (e,s): does any guard hit there?

These are unit-cost *logical* queries, not claims about equal modular arithmetic costs. A minimum cover passes every probe, because every guard is essential. The 2082 unit exceptions contain 11 whose every guard is active. Four epoch probes are necessary to reject those eleven, regardless of how many active-guard tests one uses: the union of any three epoch rejection masks misses at least one. Exhaustively examine the 499,200 distinct four-epoch sets that reject all eleven. None rejects all 2082 exceptions by itself. Therefore any complete fixed bank of these two query types needs at least five probes.

Five suffice:
```
active guard 4562284561
minus epoch 65
minus epoch 140
plus epoch 0
plus epoch 11
```
The successive remaining candidate counts are 95,63,47,11,0. This is an exact small certificate for the global minimum-inventory family, not an assertion about arbitrary prime covers. It is a literal instance of the marked-overlap idea in the abstract-structures atlas: standalone local active tests cannot reject the eleven shared configurations, and the signed epochs reject them without reconstructing the full global state.

## Standalone replay

```js
const P=[[3,2],[5,4],[17,8],[257,16],[7,3],[11,10],[31,5],[331,30],[13,12],[151,15],[41,20],[241,24],[61681,40],[61,60],[1321,60],[4562284561,120],[97,48],[673,48]].map(([p,d])=>[BigInt(p),d]);
const W=P.reduce((a,[p])=>a*p,1n),mod=(a,m)=>(a%m+m)%m;
let E=new Set;for(let x=1n,e=0;e<240;e++,x=x*2n%W)for(let [p]of P)for(let s of [1n,-1n])E.add(String(mod(x+s*p,W)));
const U=[...E].map(BigInt).filter(k=>P.every(([p])=>k%p!==0n)),A=Array(480).fill(0n),G=Array(18).fill(0n);
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
let low=481,mins=[],T=0n;
for(let i=0;i<U.length;i++){
 let k=U[i],R=[],inactive=false;
 for(let j=0;j<P.length;j++){let [p,d]=P[j],a=null,b=null;for(let x=k%p,l=0;l<d;l++,x=2n*x%p){if(x===1n)a=l;if(x===p-1n)b=l}R.push([d,a,b]);if(a===null&&b===null){inactive=true;G[j]|=1n<<BigInt(i)}}
 if(!inactive)T|=1n<<BigInt(i);
 let n=0;for(let x=0;x<240;x++)for(let s=1;s<3;s++)if(!R.some(r=>r[s]===x%r[0])){A[x+240*(s-1)]|=1n<<BigInt(i);n++}
 if(n<low){low=n;mins=[]}if(n===low)mins.push(String(k));
}
if(E.size!==8570||U.length!==2082||low!==48||pc(T)!==11||mins.join()!=="4294968617,1486376152816986989966642703822933978060602")throw Error("exception census");
const F=(1n<<BigInt(U.length))-1n;
const types=[...new Set(A.map(m=>m&T))],reach=new Set([0n]);
for(let n=0;n<3;n++){for(let v of [...reach])for(let m of types)reach.add(v|m);}
if(reach.has(T))throw Error("three epochs");
let ident=A.map((m,i)=>[m&T,i]).filter(([u])=>u!==0n),pairTypes=new Map;
for(let i=0;i<ident.length;i++)for(let j=i+1;j<ident.length;j++){let [a,x]=ident[i],[b,y]=ident[j],z=a|b;if(!pairTypes.has(z))pairTypes.set(z,[]);pairTypes.get(z).push([x,y]);}
let groups=[...pairTypes],seen=new Set;
for(let i=0;i<groups.length;i++)for(let j=i;j<groups.length;j++){if((groups[i][0]|groups[j][0])!==T)continue;for(let [a,b]of groups[i][1])for(let [c,e]of groups[j][1]){if(a===c||a===e||b===c||b===e)continue;let key=[a,b,c,e].sort((a,b)=>a-b).join();if(seen.has(key))continue;seen.add(key);if((A[a]|A[b]|A[c]|A[e])===F)throw Error("four epochs");}}
if(seen.size!==499200)throw Error("four-bank count");
let r=F,rem=[];for(let m of [G[15],A[65],A[140],A[240],A[251]]){r&=~m;rem.push(pc(r))}
if(rem.join()!=="95,63,47,11,0")throw Error("five-probe certificate");
```

Three archive transfers: signed cut switching on the tournament K4 distinguishes active components from their joint contact; the [Ferrers staircase](./brier240-global-minimum-inventory-exact-coefficient-height.md) recovers the pure phases but leaves the mixed seam; [the old torus rectangularization](./riesel-24-crt-rectangularizations-torus-slicing.md) explains why a named epoch rather than a scalar count separates residual configurations. The sharp five-read statement concerns this finite additive-exception register.
