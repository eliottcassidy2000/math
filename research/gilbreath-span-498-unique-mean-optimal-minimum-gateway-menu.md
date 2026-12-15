# One minimum gateway menu preserves every clean mean optimum and the fault guards

In the span-498 fixed residue graph, the [adaptive deadline replay](https://github.com/eliottcassidy2000/math/blob/e843a0fe8c16dc75cc52881b546f4b4c87a83fe4/research/gilbreath-span-498-adaptive-deadline-gateway-reads.md) obtains the minimum uniform average across 432 destinations with all 90 gateways available. The [joint menu result](https://github.com/eliottcassidy2000/math/blob/d9660a2a4d43e4db3b982d3de3bc5ef379e22626/research/gilbreath-span-498-joint-gateway-menu-erasure-optimum.md) gives 19 minimum six-gateway menus. **Exactly one of those 19 menus attains the unrestricted adaptive mean, and the same one works with or without the hole.** The conclusion does not rely on a worst-case read cap: it holds even if all six varying residues may be queried.

The common mean-optimal menu also attains the other clean totals (684 for a fixed order with no hole and early stopping, 502 for a separate fixed order per known hole, 586 for one common fixed order when the hole is known). It handles the [optimal one-wrong-read bank](https://github.com/eliottcassidy2000/math/blob/b4eccbbb8d3317546c99a9988b6d754492b045fc/research/weil_gilbreath_span_498_one_wrong_gateway_read.md) with a known hole, and **all four** optimal twelve-read multisets when the hole is not given. With no hole, as the number of reads at 97 goes from 0 to 3 (the complementary number at 127), the four individual banks are compatible with 16, 6, 6, 6 of the 19 menus, respectively. The other three required coordinates, 101,107,137, are each read three times. This is a joint menu-and-observation result, not a claim about scheduling actual prime gaps.

## Exact menu

Each row is a gateway's changed residue pairs from the original seed (drop modulus 151, as in the closure replay). All have physical hole 302; arrivals from the seed take 2,2,3,3,3,3 rounds respectively. Coordinates absent from a row retain their seed values.
```
47:32 89:58 97:43 107:40 113:10
47:32 89:86 97:43 113:10 127:40
47:32 89:65 97:43 101:5 113:10 137:40
47:32 89:65 97:43 101:74 107:40 113:10 127:58
47:32 89:65 97:43 101:58 107:68 113:10 127:40
47:32 89:65 97:78 101:43 113:10 127:40
```
In the pinned restricted triple replay's insertion order of the gate map their zero-based indices are 0,1,4,21,22,23.

## Enumeration and recurrence

Enumerate the 19 covers of size six in the pinned hitting-set replay. For each menu M, replace the stopping predicate on a belief set S by “the common usable gateway set of S meets M.” With a uniform destination distribution, a nonterminal query costs |S| and each nonempty child contributes its optimal total. A query constant on S can be skipped. The following records the unrestricted clean adaptive pairs (no hole, hole) for the 19 menus in the replay's order:
```
672,502   676,511   676,509   674,511   674,511   676,511   740,538   742,544   740,544   740,544   739,542   742,544   740,549   739,543   743,551   734,541   744,554   680,539   740,559
```
Without the unique optimal menu, the best totals are 674 without the hole and 509 with it. Both total counts measure uniform summation over the 432 states, not a distribution on the hole labels.

For a reproducible replay, use the data and menu enumerator from the [joint-menu note](https://github.com/eliottcassidy2000/math/blob/d9660a2a4d43e4db3b982d3de3bc5ef379e22626/research/gilbreath-span-498-joint-gateway-menu-erasure-optimum.md) that ends in `const [base,opts]=menus(C,7)`. Then append this inside its data wrapper. Here `part` is calculated once, and `common` is independent of the chosen menu. Adaptivity values use depth six, exactly the number of varying coordinates; depth four or three gives the same totals for the winning menu's no-hole or hole case.

```js
const bits=dest.map((_,i)=>bi(i)),U=(1n<<BigInt(K))-1n;
function gp(f){const H=new Map();for(let i=0;i<K;i++){
 const k=f(i);H.set(k,(H.get(k)??0n)|bits[i]);
}return [...H.values()];}
const part=cols.map(([,j])=>gp(i=>dest[i][j])),holes=gp(i=>h[i]),CC=new Map();
function common(S){
 if(CC.has(S))return CC.get(S);
 let a=G;for(let i=0;i<K&&a;i++)if(S&bits[i])a&=C[i];
 CC.set(S,a);return a;
}
function score(M,cap){
 const mem=new Map();
 function rec(S,d){
  if(common(S)&M)return 0;
  if(!d)return Infinity;
  const key=S+":"+d;if(mem.has(key))return mem.get(key);let val=Infinity;
  for(const P of part){const V=P.map(x=>x&S).filter(Boolean);if(V.length<2)continue;
   val=Math.min(val,pc(S)+V.reduce((s,x)=>s+rec(x,d-1),0));
  }
  mem.set(key,val);return val;
 }
 return [rec(U,cap),holes.reduce((s,x)=>s+rec(x,cap),0)];
}
const answer=opts.filter(M=>String(score(M,6))==="672,502");
if(answer.length!==1||String(score(G,6))!=="672,502")throw Error("average optimum");
const m=answer[0];
if(String(A.flatMap((_,i)=>m&bi(i)?[i]:[]))!=="0,1,4,21,22,23")throw Error("menu");
function wrong(bank,marked){
 const J=bank.map(p=>P.indexOf(p)),alphabet=J.map(j=>[...new Set(dest.map(s=>s[j]))]),R=new Map();
 for(let i=0;i<K;i++){
  const q=J.map(j=>dest[i][j]), put=()=>{
   const key=(marked?h[i]+":":"")+q.join("");R.set(key,(R.get(key)??G)&C[i]);
  };
  put();for(let j=0;j<q.length;j++){const v=q[j];for(const c of alphabet[j])if(c!==v){q[j]=c;put();}q[j]=v;}
 }
 const ok=opts.filter(M=>[...R.values()].every(x=>x&M));
 if(!ok.includes(m))throw Error("fault guard");
 return ok.length;
}
if(wrong([101,101,107,107,127,127,97,137],true)!==6)throw Error("marked");
const vals=[0,1,2,3].map(a=>wrong([101,101,101,107,107,107,137,137,137,...Array(a).fill(97),...Array(3-a).fill(127)],false));
if(String(vals)!=="16,6,6,6")throw Error("unmarked");
```

The terminal-set intersection, rather than recovering a single underlying state, is the operative abstraction. The [Catalan subset-profile atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) records a related separation between retaining a sufficient decision and recovering every coordinate.
