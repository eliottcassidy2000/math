# Dense A203069 clock slope is at most 21/65

Improve the [39-window bound 64/195](https://github.com/eliottcassidy2000/math/commit/0821aadf6a945100071d06f5db5a85725b71ddca) to 21/65 for every cyclic clock of length N≥39. The lower slope 5/18 is unchanged.

A legal window word has every selected translate private within the line window, and covers its positions 21,…,38. The source enumerates all 1748 legal words of weight 13, and rules out all larger weights. Start at any weight-13 word. Explore one-step shifts, retaining just legal words of weight 12 or 13. There are no walks of ten windows starting at a weight-13 word. Every shorter such walk has at most four weight-13 windows. Thus any maximal run of weights at least 12 contributes at most four weight-13 windows: start reading that run at its first 13. If the entire clock is such a run and contains a 13, repeat the cyclic word to contradict the ten-window test.

Write h for the number of 13-windows and d for the number of windows at most 11. Then h≤4d and h≤N−d. The total window weight is at most 12N+h−d≤(63/5)N, by maximizing at d=N/5. Each start is counted 39 times, proving |K|≤floor(21N/65). In particular this distinguishes mere absence of five consecutive saturated windows from forced loss *below* the neutral weight before the next cluster of saturated windows.

## Replay after the source's 1748-word enumeration

```js
function legal(w) {
  const count=new Uint8Array(60), starts=[];
  for(let i=0;i<39;i++)if(Math.floor(w/2**i)%2){
    starts.push(i); for(const d of s)count[i+d]++;
  }
  for(let i=21;i<39;i++)if(!count[i])return false;
  return starts.every(i=>s.some(d=>count[i+d]===1));
}
const layers=Array(10).fill(0);
function check(w,weight,len,hi){
  if(len>=10||hi>4)throw Error("unexpected long or heavy run");
  layers[len]++;
  for(let b=0;b<2;b++){
    const v=Math.floor(w/2)+b*2**38, h=weight+b-w%2;
    if(h===13&&words.has(v)||h===12&&legal(v))
      check(v,h,len+1,hi+Number(h===13));
  }
}
for(const w of words)check(w,13,1,1);
console.log(layers);
```

This improves the extremal bound for modular cover obstructions, not actual prime-event frequencies.

## Exact dense bound and equality language

The preceding 21/65 bound is superseded. For every N≥22, a deletion-minimal cover on the N-site clock has at most floor(5N/18) starts. Equality in the unrounded bound occurs at every multiple of 18 in this range by the [period-18 private-residue construction](https://github.com/eliottcassidy2000/math/commit/4fefc496e1e1accc6262635d241f57d7e7776644). The same construction with bounded boundary repairs gives a lower bound 5N/18−O(1) at all lengths. The [sparse slope](https://github.com/eliottcassidy2000/math/commit/4388612922a6d5f78e27480bb5b5e3c2bcec4b7f) is exactly 1/8, with [the exact period-24 correction](https://github.com/eliottcassidy2000/math/commit/45c84303830c1a5fc5f68a6c736c37d9da85654a), so the dense-to-sparse limiting ratio is exactly 20/9.

Give a legal 39-window w of weight h(w) score g(w)=6h(w)−65. Consecutive legal windows are connected if the second drops the oldest bit and appends one. The following integer certificate finds a nonnegative potential d with d(v)≥d(w)+g(v) for every such edge. The enumeration seeds every positive-gain state at d(w)≥g(w), and only transitions out of positive states then need checking. Thus every cyclic cover with N≥39 satisfies 6·39|K|≤65N, since window counts count each start 39 times. For 22≤N<39, repeat the word to length at least 39; each private residue lifts privately because its representing pair (start class, offset) is unique and the offsets are distinct modulo N.

```js
const S=[0,1,3,6,7,10,12,13,15,18,21],n=39,E=2**38;
const a=new Uint8Array(n+21),priv=new Uint8Array(n),owner=new Int8Array(n+21);
const Q=[],d=new Map(),positive=new Set(),count=[0,0,0];
function dfs(i,k,w){
 if(k+n-i<11)return;
 if(i===n){
  if(k>13)throw Error("too heavy");
  count[k-11]++;Q.push([w,k]);d.set(w,6*k-65);positive.add(w);return;
 }
 let bad=0;priv[i]=0;
 for(const s of S){
  let j=i+s,t=a[j]++;
  if(!t){owner[j]=i;priv[i]++;}else if(t===1&&!--priv[owner[j]])bad++;
 }
 if(!bad&&priv[i])dfs(i+1,k+1,w+2**i);
 for(const s of S)if(--a[i+s]===1)priv[owner[i+s]]++;
 if(i<21||a[i])dfs(i+1,k,w);
}
dfs(0,0,0);
if(String(count)!=="1411741,113360,1748")throw Error("seeds");
const memo=new Map(),queued=new Set(positive);
function legal(w,h){
 if(h>=11)return positive.has(w);
 if(memo.has(w))return memo.get(w);
 const c=new Uint8Array(n+21),K=[];let z=w;
 for(let i=0;z;i++,z=Math.floor(z/2))if(z%2){
  K.push(i);for(const s of S)c[i+s]++;
 }
 const ok=c.slice(21,n).every(Boolean)&&K.every(i=>S.some(s=>c[i+s]===1));
 memo.set(w,ok);return ok;
}
let max=0;
for(let i=0;i<Q.length;i++){
 const [w,h]=Q[i];queued.delete(w);const p=d.get(w);max=Math.max(max,p);
 for(let b=0;b<2;b++){
  const v=Math.floor(w/2)+E*b,j=h+b-w%2,t=p+6*j-65;
  if(t<=(d.get(v)??0)||!legal(v,j))continue;
  if(t>117)throw Error("unexpected potential");
  d.set(v,t);if(!queued.has(v)){queued.add(v);Q.push([v,j]);}
 }
}
if(Q.length!==4412230||d.size!==1752411||max!==117)throw Error("census");
for(const [w,p] of d){
 let h=0;for(let z=w;z;z=Math.floor(z/2))h+=z%2;
 for(let b=0;b<2;b++){
  const v=Math.floor(w/2)+E*b,j=h+b-w%2;
  if(p+6*j-65>(d.get(v)??0)&&legal(v,j))throw Error("inequality");
 }
}
```

Keeping only tight edges and peeling sources and sinks leaves 150 states and 154 edges. After removing deterministic intermediates and identifying equivalent branch states, the equality language is the two-state graph below with appended bit words, interpreted cyclically:
```
A → A   000110100010000010
B → B   010100110000010000
A → B   100110000010000110000010000010100110000010000
B → A   110100010000010100010000010000110100010000010
```
A macro edge arrives at a branch state with the same two outgoing continuations as its destination representative, so closed paths in the reduced graph lift to the tight graph. The centered privacy check below ensures that none of those tight cycles is a spurious cover. Tightness is required at every position in an equality clock, as all local slacks are nonnegative integers and sum to zero.

The two repeat blocks have length 18 and the two transitions each have length 45, so a word using both transitions has length at least 90. In particular, equality at lengths 36, 54 and 72 requires one of the two pure repeating charts; length 90 is the first at which a cyclic equality word can switch charts. This assertion concerns exact density 5/18, not sharp rounded finite-length bounds away from multiples of 18.

### Tight graph and centered privacy replay

Append to the potential certificate:
```js
const adj=new Map(),rev=new Map();
const add=(u,v)=>{
 if(!adj.has(u))adj.set(u,new Set());
 if(!rev.has(v))rev.set(v,new Set());
 adj.get(u).add(v);rev.get(v).add(u);
};
const get=w=>d.get(w)??0;
const wt=w=>{let h=0;for(;w;w=Math.floor(w/2))h+=w%2;return h;};
for(const [w,p] of d){
 const h=wt(w);
 for(let b=0;b<2;b++){
  const v=Math.floor(w/2)+E*b,j=h+b-w%2;
  if(get(v)===p+6*j-65&&legal(v,j))add(w,v);
  const u=(w%E)*2+b,l=h-Math.floor(w/E)+b;
  if(p===get(u)+6*h-65&&legal(u,l))add(u,w);
 }
}
const dead=[...new Set([...adj.keys(),...rev.keys()])]
 .filter(u=>!adj.get(u)?.size||!rev.get(u)?.size);
for(let i=0;i<dead.length;i++){
 const u=dead[i];
 for(const v of adj.get(u)??[]){rev.get(v).delete(u);if(!rev.get(v).size)dead.push(v);}
 for(const v of rev.get(u)??[]){adj.get(v).delete(u);if(!adj.get(v).size)dead.push(v);}
 adj.delete(u);rev.delete(u);
}
const branch=[...adj.keys()].filter(u=>adj.get(u).size!==1||rev.get(u).size!==1);
const edges=[];
for(const u of branch)for(let v of adj.get(u)){
 let bits=String(Math.floor(v/E));
 while(!branch.includes(v)){v=[...adj.get(v)][0];bits+=Math.floor(v/E);}
 edges.push([branch.indexOf(u),branch.indexOf(v),bits]);
}
if(adj.size!==150||[...adj.values()].reduce((s,a)=>s+a.size,0)!==154||
 String(branch)!=="108466147397,379049087045,139771519682,139771519618,47382168076,317965107724,17603561040,17603560976"||
 JSON.stringify(edges)!=="[[0,7,\"00010000110000010000010100110000010000\"],[1,2,\"00010000010\"],[2,0,\"1001100\"],[2,1,\"0001101\"],[3,0,\"1001100\"],[3,1,\"0001101\"],[4,3,\"10000010100010000010000110100010000010\"],[5,6,\"10000010000\"],[6,4,\"1101000\"],[6,5,\"0101001\"],[7,5,\"0101001\"],[7,4,\"1101000\"]]")throw Error('tight graph');
let paths=0;
function privacy(w,u,k){
 if(k<4){for(const v of adj.get(u))privacy(w+Math.floor(v/E)*2**(39+k),v,k+1);return;}
 paths++;
 const bit=i=>Math.floor(w/2**i)%2;
 if(bit(21)&&!S.some(s=>S.every(t=>t===s||!bit(21+s-t))))
  throw Error('no centered private residue');
}
for(const w of adj.keys())privacy(w,w,0);
if(paths!==166)throw Error('centered path count');
```

These are modular obstruction-clock results. They do not establish the occurrence or frequency of any prime tuple, nor change the separate 64-row seam minimum.

### Exact enumeration of equality clocks

Let c_N count equality words on a *labeled* N-clock (rotations are not quotiented), N≥22. The tight graph gives the formal identity
```
sum_(N≥1) c_N z^N/N = -log((1-z^18)^2-z^90),
```
where the coefficients at N<22 are the formal tight-word counts rather than a census of small aliased clocks. To see this, a legal cyclic binary word determines its 39-window state at each position, so c_N is the trace of the Nth power of the tight adjacency matrix. Identifying two branch states with identical outgoing rows preserves all positive power traces: factor the original adjacency as replication times the matrix of representative rows, and reverse the two factors to obtain the graph of identified states. The same reasoning applies to each branch identification. Eliminating deterministic chains now gives a two-state weighted transition matrix with diagonal z^18 and off-diagonal z^45. The determinant of I minus the original z-weighted adjacency is the determinant of I minus this weighted matrix (eliminate the internal chain blocks, whose determinants are 1). The formal trace-log identity gives the formula.

Putting N=18m, expansion yields the exact labeled count
```
c_(18m) = 36 + 18m sum_(j=1..floor(m/5)) binom(m-3j-1, 2j-1)/j.
```
Indeed the two pure cycles contribute 36; the jth mixed contribution comes from z^(90j)/(j(1-z^18)^(2j)) in the logarithm. For instance c_90=126: there are the 36 purely periodic labelings and the 90 rotations of the first mixed chart. No smaller equality clock can have a mixed chart. This gives the exact multiplicity at the optimal *unrounded* density, not the optimum or count at other residues of N.
