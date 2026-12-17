# Sharp five-gram records: one exact address and a complete XOR fault law

Fix the first and last five gaps of a positive half-gap tape of width fifteen, retaining the directed five-gram multiset. In the prime wheel model:

1. If the record admits different local first-failure depths, it has exactly **two reconstructions even before applying the wheel**. The reconstructions always differ at **gap 10**, the only physical address that always works. Thus a single comparison bit at this slot, with its threshold chosen from the record, is sufficient.
2. The exact supports of first-failure ambiguity, numbered from one, are
   `{6,10}, {8,10}, {8,9,10}, {7,8,9,10}, {6,7,8,9,10}`.
   The upper bound uses only 3, 5 and 7, with separate allowed starts; the five lower-bound examples all admit a *shared* start at every prime.
3. A fixed XOR-pool bank (defined below), with distinct reports, needs **3 pools for one erased report**, **4 for one flipped report**, and **5 for one of each**. The exact formula covers every desired distance up to 16.

These concern the left edge of a finite gap tape, not the prime-2 wall. There is no claim of unconditional consecutive-prime examples. This problem follows the [sharp width-fifteen census](https://github.com/eliottcassidy2000/math/blob/73484f845dddafa726110a687f51dd83917d8ef7/research/littlewood-gilbreath-fivegram-sharp-wheel-width-fifteen.md), the [full fixed-modulus obstruction at that width](https://github.com/eliottcassidy2000/math/blob/66b63e10576832959839238072c996e49ba5247d/research/littlewood-gilbreath-sharp-fivegram-full-modulus-collisions.md), and the [width-thirteen XOR-pool calculation](https://github.com/eliottcassidy2000/math/blob/85364f9638e37db9c088355e2869bd145abcc891/research/gilbreath-fourgram-xor-pools-complete-distance-budget.md). The last case has a circuit relation between six supports. Here five supports form a basis, so a different optimal-bank law results.

## Exact census over unbounded gaps

The pins and gram inventory determine the hidden multiset by subtracting the pinned contributions from the single-letter census in all grams. Each hidden letter position has weight five. Enumerate permutations on the five hidden slots and match every uncanceled five-gram between the tapes. Equip the positions with the resulting equality partition. Explicitly enumerate all coarsenings respecting the exact prefix equalities and inequalities, to include accidental numeric ties.

Take the six live length-five prefixes from the prior sharp-width proof. For the ordered pair orient to put the tape with *later* first failure first. Through and including the first position where the tapes differ, the leading entries of this tape must all be 1: the earlier depths are shared, and the later first failure cannot already happen on the first affected row. Invert the right-edge absolute differences, adding a positive letter at a time. Exact values on distinct labels must stay distinct. Test residue feasibility mod 3, 5 and 7, allowing different start residues on the two tapes. The surviving oriented marked counts across the six prefixes are 10, 0, 12, 0, 0, 0. Permuting the first tape's hidden symbols with its exact equality pattern gives exactly two matching words in each of these 22 cases, before checking any wheel for alternative reconstructions. Their support masks are exactly the five listed. The replay includes physical examples for each support. In particular the two swaps on {6,10} and {8,10} intersect only at 10, proving uniqueness of the fixed exact gap.

## Fixed XOR pools: exact fault law

Let the two reconstructions determine a threshold independently at each hidden gap. Where they differ, place it between the two values; where they agree both threshold replies are identical. A pool is the XOR of any nonempty subset of the five threshold replies. The pool locations are fixed across records; the thresholds are record-dependent. Distinct pools are required. Faults act on pool *reports*, not on the underlying gaps or thresholds.

Encoding supports by bits 1,2,4,8,16 for slots 6 through 10 gives 17,20,28,30,31. They span all five bits: 31 XOR 30 gives 1, 17 XOR 1 gives 16, 20 XOR 16 gives 4, 28 XOR 20 gives 8, and 30 XOR 4 XOR 8 XOR 16 gives 2. Thus the map “pool to the five cases it separates” is a bijection on binary five-vectors. Across the 31 nonzero pools the sets of ambiguity cases **missed** by a pool are therefore exactly all proper subsets of five cases, once each.

Let (s(m)) sum the (m) smallest miss-set sizes from the multiset with (\binom{5}{j}) copies of (j) for (j=0,1,2,3,4). The best minimum distance among (m) distinct pools is
$
D(m)=m-\left\lceil s(m)/5\right\rceil.
$
The total number of misses is at least (s(m)), so some case has at least its ceiling average. To attain it take all lower-cardinality layers and part of the next layer as evenly as possible. A uniform layer has a subfamily of any size whose vertex degrees differ by at most one: minimize the sum of squared degrees, and if (d_u-d_v\ge2), replace a selected set containing (u) but not (v) by its unselected (u\to v) swap. Such a set exists by counting the unequal degrees, and the swap lowers the sum. Lower layers are balanced automatically.

The minimum bank sizes for distances 1 through 16 are
```
1  3  4  5  6  8  10  11  13  15  16  19  21  24  26  31
```
A distance (2e+s+1) is necessary and sufficient to tolerate (e) flipped and (s) erased reports: after erasures, the two possible report strings must have disjoint Hamming balls of radius (e). Distance beyond 16 is impossible, because even the complete bank separates exactly 16 pools on each support.

## Exact replay

```js
function collect(k,w,P){
 let out=new Map(),idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k);
 function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[v,...t]));}
 for(const h of perm(H)){
  const B=idx.slice();h.forEach((x,i)=>B[k+i]=x);
  let diff=idx.slice(0,w-k+1).filter(i=>B.slice(i,i+k).some((x,j)=>x!==i+j));
  if(!diff.length)continue;
  function visit(i,used,M){
   if(i===diff.length){
    let C=B.map(x=>M[x]);if(M.every((x,j)=>x===C[j]))return;
    let t=new Map();function can(i){if(!t.has(i))t.set(i,t.size);return t.get(i);}
    let X=M.map(can),Y=C.map(can);
    out.set(X.join()+"/"+Y.join(),[X,Y,t.size]);return;
   }
   for(let z=0;z<diff.length;z++)if(!(used>>z&1)){
    let T=M.slice(),ok=true;
    for(let b=0;b<k;b++){
     let p=T[diff[i]+b],q=T[B[diff[z]+b]];if(p===q)continue;
     if(p<k&&q<k&&P[p]!==P[q]){ok=false;break;}
     let u=Math.min(p,q),v=Math.max(p,q);for(let j=0;j<w;j++)if(T[j]===v)T[j]=u;
    }
    if(ok)visit(i+1,used|1<<z,T);
   }
  }
  visit(0,0,idx.map((i)=>i<k?P.indexOf(P[i]):i));
 }
 return [...out.values()];
}function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function admits(A,B,n,p,joint=true){
 const x=Array(n).fill(0);x[0]=1%p;x[1]=2%p;const all=(1<<p)-1;
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}
 return false;}
 return walk(2);
}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}

function ex(a){
 a=a.slice();const tail=[];
 for(let n=a.length;n>0;n--){tail.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 let x=new Set([1]);
 for(const b of tail.reverse()){const y=new Set;for(const v of x){y.add(b+v);if(b>=v)y.add(b-v);}x=y;}
 return [...x].filter(z=>z>0);
}

function expand(C,k){
 const out=new Map();
 for(const [A,B,n] of C){let named=new Set(A.slice(0,k)).size;
  const c=Array.from({length:named},(_,i)=>i);
  function visit(i,m){if(i===n){const X=A.map(x=>c[x]),Y=B.map(x=>c[x]);if(X.some((x,j)=>x!==Y[j]))out.set(X.join()+"/"+Y.join(),[X,Y,m+1]);return;}
   for(let j=0;j<=m+1;j++){c[i]=j;visit(i+1,Math.max(m,j));}
  }visit(named,named-1);
 }return [...out.values()];
}
function bank(C,P,p,k){
 let out=[];
 const E=expand(C,k);
 for(let [A,B,n] of E){
  if(![3,5].every(q=>ad(A,B,n,q,P.map(x=>x%q),false)))continue;
  const i=A.findIndex((x,i)=>x!==B[i]), root=Array(n).fill(-1);
  P.forEach((x,j)=>root[A[j]]=x);
  function go(t,R,V){if(t===i+1){
    if(p.every(q=>ad(A,B,n,q,R.map(x=>x%q),false)))out.push({A,B,n,R,V});return;
  }
  for(let x of ex(R))if((V[A[t]]===-1||V[A[t]]===x)&&!V.some((y,j)=>x===y&&j!==A[t])){
    let w=V.slice();w[A[t]]=x;go(t+1,[...R,x],w);
  }}
  go(k,P,root);
 }return out;
}
function hist(a,k){return a.slice(k-1).map((_,i)=>a.slice(i,i+k).join(",")).sort().join("|");}
function variants(z,k,P=[]){let {A,R,n}=z,h=hist(A,k),U=new Map;
for(const mid of perm(A.slice(k,-k))){let B=[...A.slice(0,k),...mid,...A.slice(-k)];
if(hist(B,k)===h&&P.every(p=>ad(A,B,n,p,R.map(x=>x%p),false)))U.set(B.join(),B);
}
return [...U.values()];
}
const prefixes=[[1,2,4,8,16],[1,2,4,8,12],[1,2,4,8,10],[1,2,4,8,6],[1,2,4,6,2],[1,2,4,6,8]];
const C=prefixes.map(p=>collect(5,15,p)),L=C.map((c,i)=>bank(c,prefixes[i],[3,5,7],5));
if(String(L.map(a=>a.length))!=="10,0,12,0,0,0")throw Error("counts");
const mask=(a,b)=>a.slice(5,10).reduce((m,x,i)=>m|(x!==b[i+5]?1<<i:0),0);
const wanted=[17,20,28,30,31];
const actual=[...new Set(L.flat().map(({A,B})=>mask(A,B)))].sort((a,b)=>a-b);
if(String(actual)!==String(wanted)||L.flat().some(q=>variants(q,5).length!==2))throw Error("supports or fiber");
const evidence={"6,7,8,9,10":[[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2],6,5],"6,10":[[1,2,4,8,16,2,4,8,16,47,4,8,16,2,3],[1,2,4,8,16,47,4,8,16,2,4,8,16,2,3],6,5],"8,9,10":[[1,2,4,8,10,8,10,8,10,9,8,10,8,10,2],[1,2,4,8,10,8,10,9,8,10,8,10,8,10,2],9,7],"8,10":[[1,2,4,8,10,8,10,8,10,59,10,8,10,8,1],[1,2,4,8,10,8,10,59,10,8,10,8,10,8,1],9,7],"7,8,9,10":[[1,2,4,8,10,8,10,8,75,4,8,10,8,75,1],[1,2,4,8,10,8,75,4,8,10,8,10,8,75,1],8,6]};
function depth(v){let j=0;while(v.length&&v[0]===1){j++;v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));}return j;}
function off(w){let s=0;return [0,...w.map(x=>s+=2*x)];}
for(const key in evidence){
 const [a,b,d,e]=evidence[key],u=[...new Set([...off(a),...off(b)])];
 if(hist(a,5)!==hist(b,5)||String(a.slice(0,5))!==String(b.slice(0,5))||
 String(a.slice(-5))!==String(b.slice(-5))||depth(a)!==d||depth(b)!==e||d===e||
 a.flatMap((x,i)=>x!==b[i]?[i+1]:[]).join()!==key||
 [2,3,5,7,11,13,17,19,23,29,31].some(p=>new Set(u.map(t=>t%p)).size===p)||u.length>32)throw Error("witness");
}
const weights=[0,...Array(5).fill(1),...Array(10).fill(2),...Array(10).fill(3),...Array(5).fill(4)];
let s=0,D=weights.map((w,i)=>i+1-Math.ceil((s+=w)/5));
if(String(Array.from({length:16},(_,i)=>D.indexOf(i+1)+1))!=="1,3,4,5,6,8,10,11,13,15,16,19,21,24,26,31")throw Error("pool budgets");
```
