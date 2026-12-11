# Unmarked moving Rule 30 windows keep their full dyadic clock

This extends the [width-plus-two tournament](fermat_rule30_nested_odd_tournament_20261211.md) and the [fixed-prefix dyadic boundary](https://github.com/eliottcassidy2000/math/commit/487726e27b0cbe1820463126d02f4fa91b5c328a), but the observable is different: take the induced tournament on **L consecutive data/marker pairs**, omitting the old prefix and all marks. Use phase t for the ending time. For L≥3, the resulting *abstract* tournament recovers its chronological order, is rigid, and has exactly Q_(2L−2) phases, equally frequent. Here Q_w is the period of the first w bits of the pure right-frame Rule 30 orbit. Two stages do **not** suffice: the two labeled phases give isomorphic abstract tournaments, although each tournament is rigid.

## Recovering the labels

Any marker beats every previous-stage vertex and loses to its own data partner. A data vertex after the first stage has an incoming arc from the previous marker: this reads right offset zero, always a one. In a window of length at least three, every vertex before the terminal pair has indegree at least two. For the first data vertex, all subsequent markers provide them; for later data vertices, one is the preceding marker and another is the terminal marker. Every earlier marker loses to its own partner and the terminal marker.

The terminal marker has indegree one. The only other possible indegree-one vertex is the terminal data vertex. If that also has indegree one, its predecessor is the previous marker (of indegree at least two); the terminal marker, by contrast, then has an indegree-one predecessor. Thus the terminal pair can be identified and deleted whenever L≥3.

Stop peeling when three stages remain. The six-vertex base can be checked directly. Encode an orientation by the bit for i beating j in the order j=1,…,5 and i=0,…,j−1; minimize lexicographically over the 720 permutations. For initial-stage phases 0,1,2,3 the four minima are `000000001010001, 000000010010000, 000000000010010, 000000010010101`. Each has automorphism count one. This identifies the first six labels uniquely, not just their terminal pair. Reattaching the peeled pairs proves the assertion for all lengths. With two stages the minima both equal `000100`.

## Reading the phase without an old anchor

The ending data vertex compares to the preceding 2L−2 vertices of the window using right offsets 0 through 2L−3 in reverse birth order. In the right frame the update on the bit integer x is `x XOR ((x << 1) OR (x << 2))`. It is triangular and bijective after each finite truncation, so the ending profile determines all earlier profiles of at most that width by going backwards. Thus it determines the entire ordered window, and conversely is read from it. The orbit on that width is pure from time zero, has period a power of two by triangularity, and runs through Q_(2L−2) distinct states. The periods are unbounded: otherwise one common period would return the full seed after a positive time, although its highest bit moves rightward by two at each update of the bit integer. This is the right-frame adding machine, also developed by [Rowland](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf) and formalized in the [Rule 30 Prize Kit](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/CATALOG.md).

Consequently the suffix inverse limit of these **abstract** windows is a copy of the dyadic integers: the suffix projection is reduction of the ending phase. Sliding one stage is addition by one on that limit. A uniformly sampled late window spread over full periods has exactly log2 Q_(2L−2) bits of entropy despite all its arc labels having been discarded. This is not a statement about an unordered infinite tournament without its window projections, or about arbitrary moving-depth CA bits.

There is a separate cut-switching comparison. If the ordered terminal pair is marked and the other vertex labels are retained, cut switching loses *none* of the window data: the star around the terminal marker is known (it beats the old vertices and loses to the terminal data vertex). Its rooted triangle parities recover all remaining arc bits. This is the same marked-reference principle as in the [tournament cut-code dictionary](https://github.com/eliottcassidy2000/math/commit/326e3518e4b9169a298c340b23e0b33fe8d8144c), whereas the unmarked result above uses indegree and the finite base, not that extra mark.

## Exact replay

The base test tries every permutation. The larger check peels all terminal pairs except the first two, tries their 24 permutations, and checks all 876 phase windows for lengths 3 through 11.

```js

function pairs(m,pre){
 const ret=[];
 function rec(p){if(p.length===m)ret.push(p);else for(let i=0;i<m;i++)if(!p.includes(i))rec([...p,i]);}
 rec([]);return ret;
}
const perm=pairs(4), cycles=new Map;
function clock(m){
 if(cycles.has(m))return cycles.get(m);
 let x=1n,mask=(1n<<BigInt(m))-1n,X=[];
 do{X.push(x);x=(x^((x<<1n)|(x<<2n)))&mask;}while(x!==1n);
 cycles.set(m,X);return X;
}
function edge(L,t,i,j,R){
 if(i>j)return 1-edge(L,t,j,i,R);
 let a=i>>1,b=j>>1;
 if(a===b)return 1;
 if(j%2)return 0;
 const d=2*b-1-i,x=R[(t+b)%R.length];
 return Number(x>>BigInt(d)&1n);
}
function key(L,t,R,p){
 const n=2*L;let a="";
 for(let j=1;j<n;j++)for(let i=0;i<j;i++)a+=edge(L,t,p[i]??i,p[j]??j,R);
 return a;
}
function census(L){
 const R=clock(2*L-2),n=R.length,H=new Map;let rigid=0;
 for(let t=0;t<n;t++){
  let z=null,ar=0;const a=key(L,t,R,[]);
  for(const p of perm){const y=key(L,t,R,p);if(z===null||y<z)z=y;if(y===a)ar++;}
  if(ar===1)rigid++;
  const T=H.get(z)??[];T.push(t);H.set(z,T);
 }
 const vals=[...H.values()],col=vals.filter(x=>x.length>1);
 return {L,n,types:vals.length,sample:col.slice(0,10),rigid};
}

function checkBase(L,expected){
 const R=clock(2*L-2),n=R.length,all=pairs(2*L);
 return Array.from({length:n},(_,t)=>{
  const w=key(L,t,R,[]),a=all.map(p=>key(L,t,R,p)).sort();
  if(a.filter(y=>y===w).length!==1)throw Error("base automorphism");
  if(a[0]!==expected[t])throw Error("canonical table");
  return a[0];
 });
}
checkBase(2,["000100","000100"]);
const base=checkBase(3,["000000001010001","000000010010000","000000000010010","000000010010101"]);
if(new Set(base).size!==4)throw Error("three-stage separation");
const out=Array.from({length:9},(_,i)=>census(i+3));
if(out.some(x=>x.n!==x.types||x.rigid!==x.n))throw Error("phase identity");
if(out.map(x=>x.n).join()!=="4,8,32,64,64,64,128,256,256")throw Error("period table");
console.log(out);

```
