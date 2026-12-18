# The cap-42 pair at spacing 150 has exact composite-guard ceiling 89

The [actual cap-42 collision](https://github.com/eliottcassidy2000/math/blob/a5b619f5ca08ee9cac8de1edead7dec7da88bc7b/research/weil-gilbreath-actual-prime-sharp-tied-gap-cap-42.md) finds the two width-seven shapes separately on primes. The [seven-chunk inventory sieve](https://github.com/eliottcassidy2000/math/blob/f9d1b256aec39c217c0d4b61347b52221c4239bc/research/weil-gilbreath-seven-chunk-inventory-prime-veto.md) rejects one specific digit fiber at 107. Drop the digit inventory, keep the *actual consecutiveness requirements*, and ask a different exact question: how high must the largest prime guard be to force every interior unmarked site composite while leaving all sixteen marked sites untouched?

For the order A then B with starts separated by 150, the answer is **89**. This is a guard-cover optimum. It is not a claim that the two blocks actually occur at distance 150.

## Geometry and the CRT witness

In half-units take A=(0,1,21,27,34,40,60,72) and B=(0,1,22,25,36,39,60,72), with B translated by 75. The ordinary gap cap is 42. The two original shapes agree in their first three raw moments (255,12711,721497) and have exactly the same full ternary comparison tape, including ties, with positive apices 1 and 7 in half-units. For each shape guard all odd sites strictly between its endpoints except the marked sites. There are 130 such half-offsets. The intervening sites between the two blocks do not need guards.

For a prime p≥3, the row r denotes the condition n≡−2r (mod p). The exact winning rows (p,r) are
```
3:2  5:3  7:3  11:2  13:2  17:2  19:6  23:16  29:26  31:6  37:30  41:23  43:38  47:22  53:49  59:9  61:4  67:42  71:46  73:51  79:12  83:61  89:7
```
Take n odd as well. CRT gives the integer progression
```
n = 2666128842078150177418779737889809 mod 23768741896345550770650537601358310.
```
Direct residue checks touch all 130 guards and none of the sixteen marked sites. The row 89:7 is the only cover of half-offsets 7 and 96 in this witness. All sites are greater than 89 on the positive progression, so a guard divisor is proper. The sixteen marked forms in the progression are admissible: no prime in the modulus divides a marked form, and any other prime exceeds 89, hence cannot be filled by sixteen roots. Thus Dickson's conjecture would produce infinitely many genuine paired consecutive-prime blocks at spacing 150. No actual realization at that spacing is asserted here.

## Exhaustive lower bound

Each prime can use at most one residue row and can never touch a marked site. The residues at 3,5,7 are forced, namely 2,3,3, and together cover 77 of the 130 guards. For cutoff 83 the exact recursion below visits 997 nodes and rejects all choices on the remaining 53 addresses. For cutoff 89 it visits 2,772 nodes up to the witness. The recursion discards a node if an uncovered guard is absent from the union of the remaining rows or if the sum of their separate maximum gains is less than the number still uncovered. If the latter sum is S and the current prime's maximum gain is m, that prime must achieve at least n−S+m of the n remaining guards. Branching on distinct resulting guard subsets therefore loses no possible completion.

```js
const A=[0,1,21,27,34,40,60,72],B=[0,1,22,25,36,39,60,72];
const M=[...A,...B.map(x=>75+x)];
const G=Array.from({length:148},(_,i)=>i).filter(i=>(i<73||i>=75)&&!M.includes(i));
const legal=p=>Array.from({length:p},(_,r)=>r).filter(r=>!M.some(x=>x%p===r));
const free=G.filter(i=>![3,5,7].some(p=>legal(p).includes(i%p)));
const seq=[11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89];
const pc=t=>{let c=0;for(;t;t&=t-1n)c++;return c;};
function test(H){
 const ps=seq.filter(x=>x<=H), rows=ps.map(p=>legal(p).map(r=>[r,free.reduce((s,x,i)=>x%p===r?s|1n<<BigInt(i):s,0n)]).filter(x=>x[1]));
 let nodes=0;const bad=new Set();
 function dfs(f,left,n){
  if(!n)return [];if(!f)return null;nodes++;
  const z=(left<<24n)|BigInt(f);if(bad.has(z))return null;
  let arr=[],S=0,V=0n;
  for(let q=f;q;q&=q-1){
   const i=31-Math.clz32(q&-q), m=new Map();
   for(const [r,t] of rows[i]){const a=left&t;if(a&&!m.has(a))m.set(a,[r,a,pc(a)]);}
   const O=[...m.values()].sort((a,b)=>b[2]-a[2]),mx=O[0]?.[2]??0;
   for(const [,t] of O)V|=t;S+=mx;arr.push([i,O,mx]);
  }
  if(V!==left||S<n){bad.add(z);return null;}
  let pick=null;
  for(const a of arr){const min=n-S+a[2],ct=a[1].filter(x=>x[2]>=min).length+Number(min<=0),score=ct/(a[2]||.1);
    if(!pick||score<pick[4])pick=[...a,min,score];}
  const [i,O,mx,min]=pick,nf=f^(1<<i);
  for(const [r,t,c] of O){if(c<min)break;const w=dfs(nf,left^t,n-c);if(w)return [[ps[i],r],...w];}
  if(min<=0){const w=dfs(nf,left,n);if(w)return w;}bad.add(z);return null;
 }
 const witness=dfs((1<<ps.length)-1,(1n<<BigInt(free.length))-1n,free.length);
 return {nodes,witness};
}
if(G.length!==130||free.length!==53)throw Error('shape');
const lo=test(83), hi=test(89);
if(lo.nodes!==997||lo.witness||hi.nodes!==2772||!hi.witness)throw Error('bracket');
const rows=[[3,2],[5,3],[7,3],...hi.witness];
if(!G.every(x=>rows.some(([p,r])=>x%p===r))||M.some(x=>rows.some(([p,r])=>x%p===r)))throw Error('cover');
```

The distinction from [the earlier span-65 guard packing](https://github.com/eliottcassidy2000/math/blob/dab118c2771f3960d0e56b82d4ebf19fb67efd7c/research/littlewood-gilbreath-span65-nearest-partner-and-singular-ratio.md) and the abstract [fixed-digit wheel selector](https://github.com/eliottcassidy2000/abstract-structures/blob/fcbe271edba6a742f0b8b2d8eb37b160fbc79ada/abstract-concepts/gilbreath-cap42-seven-chunk-square-cube-selector.md) is which layer is enforced: this certificate chooses exact composite roots for **all** interlopers without imposing a digit histogram. It neither chooses the actual primes nor rules out guards larger than 89 in an eventual realization.


## The reverse order needs spacing 210, and its ceiling is also 89

Keep the given orientation of each shape and place B before A. The minimum possible spacing among starts above the tested wheel primes is **210**, conditional on Dickson for attainability. Indeed, at a half-spacing 1≤d≤72, compare the marked sets on the overlap: every site marked by either block and lying in the other must be marked by both. Only d=72 satisfies this in either order, and then the union fills the 5-wheel. For d>72, the 3- and 5-wheels both force d≡0 mod 15: each shape occupies every residue except a common missing class of those individual wheels. The first three candidates are 75,90,105. In reverse order 75 and 90 fill the 7-wheel, while 105 misses every prime wheel through 13 and hence is admissible (only sixteen sites). Forward order passes already at 75. Thus reversing the order at ordinary spacing 150 is impossible for actual primes greater than 7, entirely irrespective of histogram or guard height. This is not a comparison to simultaneous reflection and reversal of the entire board.

At the first reverse spacing the guards still require **89**, with 78 of 130 covered by forced rows at 3,5,7. The same search as above rejects 83 in 8,874 nodes and returns a witness at 89 in 25,343 nodes. Substitute B for A and A for B in the first line of the replay, change the translate 75 to 105, the drawn length 148 to 178 and the filter i>=75 to i>=105. Update the two node-count assertions and the remaining-guard count to 52. The sorted witness rows are
```
3:2  5:3  7:3  11:4  13:3  17:6  19:8  23:12  29:21  31:19  37:6  41:7  43:6  47:17  53:16  59:44  61:34  67:54  71:9  73:51  79:30  83:61  89:67
```
With n odd, these give n=19979754943050093089458387265540369 mod 23768741896345550770650537601358310. Its sixteen marked forms are admissible just as in the forward construction and its 130 guard sites are composite throughout the large positive progression. This proves the conditional attainability at 210 as well as the exact finite guard ceiling; it does not find an actual prime realization.
