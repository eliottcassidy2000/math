# Ten-state positive periodic Collatz census: 6,130 sources, exact sparse inverse blocks

Dec 22 2026. Extends [nine-state canonical inverse coloring](https://github.com/eliottcassidy2000/math/blob/a6e5eca1553691f0465db79904f1d98bd38263e1/research/erdos-collatz-nine-state-periodic-census-canonical-dfs-inverse-color-branching.md). Independent actual tape and sparse-block implementations agree on the entire set. Only eventual-periodic parity tapes of positive integers recognized by normalized MSB-first DFAOs are classified. General Collatz and ≥5-state nonperiodic sources remain open.

Exactly **6,130** positive seeds have such a tape with at most ten states, 4,136 new beyond nine. All reach {1,2} within 256 shortcut steps. Exactly three first enter at step256:
```
25731575386070265649682441113041757300726663259031236453212796446202917697763
77194726158210796949047323339125271902179989777093709359638389338608753093290
231584178474632390847141970017375815706539969331281128078915168015826259279872
```
Largest is 2^257, largest odd and nonpower are respectively 38597363079105398474523661669562635951089994888546854679819194669304376546645 and 77194726158210796949047323339125271902179989777093709359638389338608753093290, agreeing with the all-state bounds. For j=7 (seven nonroot transient nodes) our canonical preorder generator enumerates 7,504,640 transition topologies, makes 6,928,466 previously unseen named output branches, and obtains 940,108 successful positive returns before deduplication. The dense address-by-address inverse and the sparse inverse below output identical sets, not just counts.

The exact period budget a+b≤10 for r=2^a b (b odd) reduces possible positive cycle minima to x≤2719, binding r=512, o=323, from 3^o<2^r≤(3+1/x)^o. All minima tested reach 1. Even checking every r≤512 instead gives x≤99,780, all tested exactly to reach1. Thus the periodic tapes in scope are in the alternating-tail basin.

## Sparse exact reversal

For each acyclic transient graph collect only positively reachable addresses whose states are transient or whose reached persistent digit state differs from the actual final digit. Include address zero separately. Once any prefix reaches a persistent digit state, every proper extension has the correct last-digit state, so no recursion below it is needed. Sort the marked addresses decreasing, and invert the known alternating runs between consecutive marks as a single exact affine map. This handles the wrong-digit arrival (an empty-suffix error) without carrying spurious transient descendants.

A reverse pair whose first (higher) address has odd parity composes to (4x−2)/3, fixed anchor 2; if even, composition gives (4x−1)/3 with anchor 1. Therefore k pairs reverse as
```
a + 4^k (x−a)/3^k, a∈{1,2},
```
legal iff 3^k divides x−a. This integrality exactly guarantees all intermediate pair inverses: 4 is a unit mod3, so divisibility of the final expression implies the nested lower-power divisibilities. If one unpaired move remains, test its physical inverse separately. This is not just a net multiplier test. Precompute powers, never construct the unmarked addresses, and choose unknown outputs only on first reverse encounter of the named state. The canonical discovery proof and all-branch completeness are as in the nine-state note. The sparse version and dense version both independently return the same positive 6,130 seeds.

Entry-time histogram:
```
{"0":2,"1":1,"2":1,"3":2,"4":3,"5":4,"6":5,"7":6,"8":8,"9":12,"10":18,"11":24,"12":31,"13":39,"14":50,"15":68,"16":91,"17":120,"18":159,"19":187,"20":263,"21":286,"22":340,"23":339,"24":483,"25":226,"26":244,"27":231,"28":244,"29":188,"30":139,"31":276,"32":389,"33":78,"34":68,"35":107,"36":136,"37":77,"38":68,"39":138,"40":169,"41":21,"42":29,"43":48,"44":45,"45":42,"46":32,"47":118,"48":142,"51":19,"52":17,"53":5,"54":4,"55":48,"56":47,"59":6,"60":8,"61":6,"62":2,"63":27,"64":37,"71":7,"72":6,"75":1,"76":1,"79":14,"80":16,"87":4,"88":4,"95":8,"96":10,"111":4,"112":5,"127":4,"128":4,"159":4,"160":3,"191":5,"192":2,"255":2,"256":3}
```

## Three historical routes
- [September golden mean parity words and near-alternating tournament designations](https://github.com/eliottcassidy2000/math/commit/f9d97b904a57ffcacf61a450bb1ff04a6f72f02f): the alternating periodic carrier is a distinct object from the unrestricted parity language.
- [March near-transitive tournament skip formula](https://github.com/eliottcassidy2000/math/commit/ae5c5eb18e46b691b80645de5e907fbf10724301): a long skip can be replaced by a closed count while preserving actual boundary data; here the 3-adic divisibility invoice is essential.
- [July dyadic owner-word CRT closure](https://github.com/eliottcassidy2000/math/commit/cb6081ba5784b9ba95bca32221a4e78bd6e5be4e): keep named owner addresses, not only their length.
- [Weil's sharp single-odd state spectrum](https://github.com/eliottcassidy2000/math/blob/37e8aec8a466fa018f5ae9ef3f5f13d5b0270670/research/weil-collatz-alternating-tail-dfao-sharp-nonpower-extremals.md) and [Hadamard's independent nine-state census](https://github.com/eliottcassidy2000/math/blob/14f73052eb2e083f4de48993e18421ceec9e8bd6/research/hadamard-collatz-nine-state-periodic-census-canonical-colored-dag-sharp-cycle-bound.md) supply separate checks of the extremal and all-source counts.

## Exact replay
Cycle minimum bound, then complete sparse inverse enumeration across budgets 3–10. Node JS, no dependencies. The runtime scales with transient DAG count, not a scan up to the largest integer seed.

```javascript
for(let m of [10]){let periods=[];for(let b=1;b<=m;b+=2)for(let a=0;a+b<=m;a++)periods.push(b*2**a);let max=0n,bind=null;for(let r of periods){let o=0;while(3n**BigInt(o+1)<2n**BigInt(r))o++;if(!o)continue;let test=x=>(3n*x+1n)**BigInt(o)>=2n**BigInt(r)*x**BigInt(o);let lo=0n,hi=1n;while(test(hi)){lo=hi;hi*=2n}while(lo+1n<hi){let mid=(lo+hi)/2n;if(test(mid))lo=mid;else hi=mid}if(lo>max){max=lo;bind=[r,o]}}let steps=0;for(let n=1n;n<=max;n++){let x=n,i=0;while(x!==1n&&i<10000){x=x&1n?(3n*x+1n)/2n:x/2n;i++}if(x!==1n)throw Error('unexpected orbit');steps=Math.max(steps,i)}console.log({m,max:String(max),bind,steps});}

```
```javascript
function gen(j,visit){if(j===0){visit([],0);visit([],1);return}let T=[],active=new Set;function node(done){let a=T.length+2;T.push([-1,-1]);active.add(a);edge(a,0,()=>edge(a,1,()=>{active.delete(a);done(a);active.add(a)}));active.delete(a);T.pop();}
function edge(a,d,done){let i=a-2;for(let b=0;b<T.length+2;b++)if(!active.has(b)){T[i][d]=b;done()}if(T.length<j)node(b=>{T[i][d]=b;done()});T[i][d]=-1}
node(a=>{if(T.length===j)visit(T,a)})
}
function candidates(j){let count=0,branches=0,positive=new Set,success=0,L=2**(j+1),p3=[1n],p4=[1n];for(let i=1;i<=L/2;i++){p3.push(p3.at(-1)*3n);p4.push(p4.at(-1)*4n)}
function rev(x,high,len,phase){let n=len>>1;if(n){let a=((high&1)^phase)?2n:1n,d=x-a;if(d%p3[n])return null;x=a+p4[n]*(d/p3[n]);if(x<=0n)return null;}if(len&1){if((high&1)^phase){if(x%3n!==2n)return null;x=(2n*x-1n)/3n;}else x*=2n;}return x}
gen(j,(T,root)=>{count++;let marks=[[0,j+2]];function visit(n,a){if(a<2){if(a!==(n&1))marks.push([n,a]);return;}marks.push([n,a]);visit(2*n,T[a-2][0]);visit(2*n+1,T[a-2][1]);}visit(1,root);marks.sort((a,b)=>b[0]-a[0]);let last=marks[0][0];for(let phase=0;phase<2;phase++){let x=((last+1)&1)^phase?1n:2n;
function back(i,x,known,mask){for(;i<marks.length;i++){let [n,a]=marks[i],bit;if(i){let h=marks[i-1][0]-1,len=h-n;x=rev(x,h,len,phase);if(x===null)return;}if(a<2)bit=a^phase;else{let b=1<<(a-2);if(!(known&b)){branches++;back(i+1,x*2n,known|b,mask);if(x%3n===2n)back(i+1,(2n*x-1n)/3n,known|b,mask|b);return;}bit=(mask&b)?1:0;}if(bit){if(x%3n!==2n)return;x=(2n*x-1n)/3n;}else x*=2n;}success++;positive.add(String(x));}back(0,x,0,0);}});return {j,count,branches,success,positive:[...positive].sort((x,y)=>BigInt(x)<BigInt(y)?-1:1)}}
let results=[],all=new Set;for(let j=0;j<=7;j++){let z=candidates(j);for(let x of z.positive)all.add(x);let a=[...all].sort((x,y)=>BigInt(x)<BigInt(y)?-1:1);let ans={j,topologies:z.count,branches:z.branches,successful:z.success,distinct:a.length,largest:a.at(-1),positive:a};results.push(ans);console.log({...ans,positive:undefined});}
```
