# Exact coefficient heights across all 3,317,760 period-240 minimum-cover classes

The full 21-prime bank has minimum 18 by [Shannon](./shannon-brier240-global-eighteen-guard-optimum.md), and the minimum inventory is unique by [Euler](./euler-brier240-global-unique-minimal-prime-inventory.md): omit precisely the order-80 and two order-240 primes. (An independent label-preserving check of Shannon's residual boards tested 15,600 available inventories, 13,440 capacity exclusions and 2,450,268 recursive calls; exactly 24 normalized residual/inventory pairs pass.)

The normalized 24 survivors have an additional exact structure. In the pure dyadic chart all four minus phases are zero. The large mixed guards have minus phase 0 at 7, minus phase 5 at 11, minus phase a at 31, minus phase b at 331, where
[
  a\in\{1,2,3,4\},\quad b\in(\mathbb Z/30)^\times,\quad b\not\equiv a\pmod5.
]
The 24 choices form three orbits of eight under units of the odd CRT axis (fixing the dyadic axis). The invariant is b/a modulo 5 in {2,3,4}; multiplying by an odd-axis unit normalizes a=1 and b=1 mod 3. The three representatives are b=7,13,19.

## Exact result

Independently matching [Shannon's full phase census](./shannon-brier240-all-eighteen-guard-phase-orbits-and-erasure.md), each of those three normalized charts has **288 completions** by the remaining ten primes. No dominated row is discarded for the counting stage; duplicate restricted masks retain their named phase multiplicities. Hence there are 24×288=6912 normalized completions.

The global sign exchange uniquely selects the orientation with the larger pure cover in the plus lane. Its single uncovered pure plus residue modulo 16 selects the unique dyadic translation to zero. Normalization of the guard at 7 and the mod-5 coordinate of 11 then uniquely selects the translation modulo 15. Thus there are 480 distinct signed translations of every normalized coefficient, and no overlap between normalized charts. In total **3,317,760 distinct coefficient classes modulo the common modulus**
```
2973432870367815856860212156860722902606370
```
**exhaust all minimum 18-prime period-240 covers.** The pure dyadic phases are determined by their union: the plus lane must cover all but one residue; after the order-2 guard, its three remaining masks are disjoint of sizes 4,2,1. This determines the 4,8,16 phases in terms of the one missing residue.

For a cover let J be the number of epochs protected in both signs against every single erasure, and L the maximum signed-cell loss from any one guard deletion. The full census and minimal positive odd CRT representative at each exact pair are:

| J | L | Number of distinct coefficients | Minimum representative |
|---:|---:|---:|---:|
|23|104|737280|39305572346197978255597908914623153|
|24|104|1474560|1910750380545351442249561529157196421|
|27|108|368640|3615149999025207699610254923953320437|
|28|108|737280|2015324606644604510788927580478361271|

The exact Pareto frontier is (24,104) and (28,108). The least coefficient globally within the minimum-cardinality complete period-240 inventory occurs instead at (23,104). Its row certificate (prime, order, minus, plus) is
```
[[3,2,0,1],[5,4,1,3],[17,8,3,7],[257,16,15,7],[7,3,null,0],[11,10,1,6],[31,5,null,0],[331,30,13,28],[13,12,2,8],[151,15,null,4],[41,20,12,2],[241,24,7,19],[61681,40,38,18],[61,60,22,52],[1321,60,44,14],[4562284561,120,98,38],[97,48,23,47],[673,48,39,15]]
```
It is a Brier number, as it exceeds every guard. This is not the least Brier number with arbitrary periods or arbitrary guard counts.

## Reproducible completion and CRT replay

The following starts with the 24 passing residual boards of the cited global proof and independently enumerates all completions via the three representatives. For each guard, group projected masks but keep all phase choices. A guard must cover any still-uncovered cell inaccessible to every other remaining guard. A capacity bound on the other guards gives another necessary filter. Choose the guard having the fewest remaining options; every solution has one unique branch. Cache failures only. The global 17 exclusion guarantees that no complete 18-row solution can have a remaining unused guard. Multiplying the coefficient by 2 rotates phases, while raising k to an odd unit power u applies multiplication by u to the clock; the CRT units in this enumeration are 1 mod 16 and run through all units mod 15.

```js
const mod=(a,m)=>(a%m+m)%m;
function pc(x){let c=0;for(;x;x&=x-1n)c++;return c}
const bank=[[13,12],[151,15],[41,20],[241,24],[61681,40],[61,60],[1321,60],[4562284561,120],[97,48],[673,48]];
const row=(p,d,r,s=0)=>d%2?[p,d,s===0?r:null,s===1?r:null]:[p,d,r,(r+d/2)%d];
let rowsAll=[];
for(let b of [7,13,19]){
 const fixed=[[3,2,0,1],[5,4,0,2],[17,8,0,4],[257,16,0,8],[7,3,0,null],[11,10,5,0],[31,5,1,null],[331,30,b,(b+15)%30]];
 let cells=[];for(let s=0;s<2;s++)for(let e=0;e<240;e++)if(!fixed.some(r=>r[2+s]===e%r[1]))cells.push({s,e});
 const full=(1n<<BigInt(cells.length))-1n;
 const opts=bank.map(([p,d])=>{let m=new Map;for(let s=0;s<(d%2?2:1);s++)for(let r=0;r<d;r++){let z=0n;for(let i=0;i<cells.length;i++){let x=cells[i];if(d%2?x.s===s&&x.e%d===r:x.e%d===(r+x.s*d/2)%d)z|=1n<<BigInt(i)}if(z){if(!m.has(z))m.set(z,[]);m.get(z).push([r,s])}}return [...m].map(([z,vals])=>({z,vals}))});
 let memo=new Set(),solutions=[],selected=[];
 function go(U,avail){
 if(!U){if(!avail)solutions.push(selected.slice());return}if(!avail)return;
 let key=U+":"+avail;if(memo.has(key))return;
 let active=opts.map((a,i)=>avail>>i&1?a.filter(x=>x.z&U):[]),unions=active.map(a=>a.reduce((s,x)=>s|x.z,0n)),caps=active.map(a=>Math.max(0,...a.map(x=>pc(x.z&U))));
 let need=pc(U),sum=caps.reduce((a,b)=>a+b,0);if(sum<need){memo.add(key);return}
 let best=null,bi=-1;
 for(let i=0;i<10;i++)if(avail>>i&1){
 let essential=U&~unions.reduce((z,x,j)=>z|(i===j?0n:x),0n);
 let cand=active[i].filter(x=>(x.z&essential)===essential&&pc(x.z&U)>=need-(sum-caps[i]));
 if(!cand.length){memo.add(key);return}
 if(best===null||cand.length<best.length){best=cand;bi=i}
 }
 let prev=solutions.length;for(let x of best)for(let [r,s] of x.vals){selected[bi]=[r,s];go(U&~x.z,avail^(1<<bi));}
 if(solutions.length===prev)memo.add(key);
 }
 go(full,1023);
 if(solutions.length!==288||new Set(solutions.map(v=>JSON.stringify(v))).size!==288)throw Error("count");
 for(let v of solutions){let R=fixed.concat(v.map(([r,s],i)=>row(...bank[i],r,s)));for(let x=0;x<240;x++)for(let a=2;a<4;a++)if(!R.some(r=>r[a]===x%r[1]))throw Error("hole");rowsAll.push(R)}
}
function inv(x,m){let a=m,b=mod(x,m),u=0n,v=1n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1n)throw Error("not unit");return mod(u,m)}
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
function crt(R){let k=1n,M=2n;for(const [p,d,a,b] of R){const P=BigInt(p),v=a===null?-inv(2n**BigInt(b),P):inv(2n**BigInt(a),P);k+=M*mod((v-k)*inv(M,P),P);M*=P}return [k,M]}
let us=[];for(let u=1;u<240;u+=16)if(u%3&&u%5)us.push(u);
let minima={},count=0,hist={};
for(const R of rowsAll){let J=0,loss=Array(18).fill(0); for(let x=0;x<240;x++){let hits=[2,3].map(s=>R.map((r,i)=>r[s]===x%r[1]?i:-1).filter(i=>i>=0));J+=+(hits.every(a=>a.length>=2));for(let a of hits)if(a.length===1)loss[a[0]]++}
 let key=[J,Math.max(...loss)].join(),[k,M]=crt(R),m=M/2n;
 hist[key]=(hist[key]||0)+3840;
 for(let u of us){let x=pow(k,BigInt(u),m);for(let t=0;t<240;t++){for(let s of [1,-1]){let y=s===1?x:m-x;let r=y%2n?y:y+m;count++;if(minima[key]===undefined||r<minima[key])minima[key]=r;}x=x*2n%m}}}
if(count!==3317760||Object.keys(hist).length!==4||hist["23,104"]!==737280||hist["24,104"]!==1474560||hist["27,108"]!==368640||hist["28,108"]!==737280)throw Error("histogram");
if(minima["23,104"]!==39305572346197978255597908914623153n||minima["24,104"]!==1910750380545351442249561529157196421n||minima["27,108"]!==3615149999025207699610254923953320437n||minima["28,108"]!==2015324606644604510788927580478361271n)throw Error("height");
```

## Structural transfer

* The pure dyadic chart is a *nested Ferrers staircase*: the missing top residue fixes all shorter seams. This is a case where the coarse union recovers the four named phases exactly rather than merely supplying a capacity bound.
* The 4-by-6 residual board reduces to a three-class ratio invariant, a finite analogue of the [marked torus CRT chart](./riesel-24-crt-rectangularizations-torus-slicing.md). The full 18-guard arithmetic orbit retains more than the three classes.
* [A06 in the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the least integer height and maximal erasure protection are distinct objective functions, even though both are evaluated on exactly the same integral CRT frame.
