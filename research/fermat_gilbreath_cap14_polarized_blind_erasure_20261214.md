# A fixed wire polarity removes the cap-14 erasure label

Take the 58-label, gap-cap-14, second absolute difference 2 mod 3 shape family used in the [mixed-bit erasure result](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md). The trusted seven-bit window is at depth 44 and offset 3, and it leaves 20 disjoint doubleton fibers. Tap ID 3i+b denotes bit b of half-gap i, zero-based.

**Exact result.** Six distinct taps suffice to append a single fixed checksum bit, without either encoder or decoder seeing the erasure index. Use taps (3,4,78,90,165,166), least significant first. In raw coordinates fill missing bits of the first three wires with 1 and the last three with 0. Equivalently, invert the first three wires before a physical zero-fill and undo those fixed inversions before evaluating the checksum. The same rule handles no erasure. Five taps are impossible even when the erased index is supplied. At six taps, at least three default ones are necessary: the only valid (support, default) pairs have this support and default masks 7 or 56. Thus the eight-tap optimum for uniform literal zero-fill in [Hardy's calculation](https://github.com/eliottcassidy2000/math/blob/3f4ab7cadb43dc1d5fe2146b0c856b266e4d7a8b/research/hardy_cap14_eight_taps_erasure_blind_nonlinear_checksum_20261214.md) is a cost of fixed *polarity*, not a price for losing the index itself. For the eight-tap support in Hardy's note, the replay below also tests the stronger requirement that the decoder not know the index.

### A quotient graph with unequal erasures

For a projected word x and fixed fill mask f, write B_f(x) for x and all words obtained by replacing one bit of x by the corresponding bit of f. For every collision pair (x,y), add every edge in B_f(x) × B_f(y), including possible loops. This graph has a two-coloring iff a single fixed one-bit label recovers the shape from the base window and checksum alone. Necessity uses outcomes possibly produced by **different** erased positions on the two sides; testing only equal erasures does not suffice when the decoder also lacks the index. Sufficiency is immediate because each possible checksum from one side is opposite to every possible checksum from the other. If replacement is allowed to be adversarial (a full Hamming-radius-one ball), the original distance-two collision pairs give intersecting balls even with all taps: fixed defaults, rather than arbitrary corruption, are essential.

For f=7 on the stated taps, a cubic checksum is the XOR of the squarefree monomials with support masks 1, 4, 5, 8, 12, 17, 19, 20, 22, 24, 26, 32, 36, 40, 48, 50. Mask m contributes 1 at input w exactly when (w & m) = m. This polynomial is tested against *all* pairs of local observations, including the uncut word, not only within one erasure class.

### Reproducible enumeration

Run the following after the definition of `shapes()` in the [pinned shape generator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) and before its first invocation. Two collision supports of size two, {3,4} and {165,166}, force these four taps: a projected difference of size at most one has a common observation after an erasure in that coordinate. Of the 13,861 completions by two taps, exactly 160 give distance at least two on every collision pair. The remaining enumeration is only 160 × 64 two-color tests. This is a finite shape-recovery result, not a proof that these shapes occur on the prime tape and not a Gilbreath wall bound.

```js
const S=shapes();
const G=S[58].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
const X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
const F=new Map;
G.forEach((g,i)=>{let r=g.map(x=>x&1);for(let t=0;t<44;t++)r=r.slice(1).map((v,p)=>v^r[p]);const key=r.slice(3,10).join('');if(!F.has(key))F.set(key,[]);F.get(key).push(i);});
const E=[...F.values()].filter(z=>z.length===2);
const Z=E.map(([u,v])=>X[u].flatMap((x,p)=>x===X[v][p]?[]:[p]));
const forced=[3,4,165,166], witness=[3,4,78,90,165,166];

const D=X[0].map((_,p)=>Z.reduce((a,L,e)=>a|(L.includes(p)?1<<e:0),0));let U=0,V=0;for(const p of forced){V|=U&D[p];U|=D[p];}
const all=(1<<Z.length)-1, O=D.map((_,p)=>p).filter(p=>!forced.includes(p));
function solve(T, mask, fill=0, cross=false){
 let A=new Int16Array(1<<T.length), h=new Int8Array(A.length);for(let i=0;i<A.length;i++)A[i]=i;
 function rt(x){let j=0;while(A[x]!==x){j^=h[x];x=A[x];}return [x,j];}
 function edge(x,y){const [a,u]=rt(x),[b,v]=rt(y);if(a===b)return u!==v;A[a]=b;h[a]=u^v^1;return true;}
 for(const [u,v] of E){
  let wx=0,zy=0;for(let p=0;p<T.length;p++){wx|=X[u][T[p]]<<p;zy|=X[v][T[p]]<<p;}
  for(let i=mask;i;i&=i-1){const a=i&-i;for(let j=cross?mask:a;j;j&=j-1){const b=j&-j;
   if(!edge((wx&~a)|(fill&a),(zy&~b)|(fill&b)))return null;
  }}
 }
 return Array.from(A,(_,i)=>rt(i)[1]).join("");
}

const assert=(x)=>{if(!x)throw Error("erasure certificate");};
assert(G.length===72 && E.length===20 && [...F.values()].every(x=>x.length<=2));
assert(Z.some(z=>z.join()==="3,4") && Z.some(z=>z.join()==="165,166"));
let eligible=0;const solutions=[];
for(let i=0;i<O.length;i++)for(let j=i+1;j<O.length;j++){
  const d=D[O[i]], h=D[O[j]];
  if((V|(U&(d|h))|(d&h))!==all)continue;
  eligible++;
  const t=[...forced,O[i],O[j]].sort((a,b)=>a-b);
  for(let f=0;f<64;f++)if(solve(t,63,f,true))solutions.push([t,f]);
}
assert(eligible===160);
assert(JSON.stringify(solutions)===JSON.stringify([[witness,7],[witness,56]]));
function verify(t,fill,checksum){
 const a=[0,...t.map((_,i)=>1<<i)];
 const w=u=>t.reduce((s,p,i)=>s+(X[u][p]<<i),0);
 for(const [u,v] of E)for(const p of a)for(const q of a)
  assert(checksum((w(u)&~p)|(p&fill))!==checksum((w(v)&~q)|(q&fill)));
}
const m=[1,4,5,8,12,17,19,20,22,24,26,32,36,40,48,50];
verify(witness,7,w=>m.reduce((p,k)=>p^Number((w&k)===k),0));
const eight=[3,4,41,78,90,102,165,166], C="0000000000000000000000000000000010000000000000000000000100000000110000000000000000000000000000001000000000000000000000010000010001000000000000000000000100000000000000010000000000010111000001001100000000000000000000010000010000000001000001000001011101001100";
verify(eight,0,w=>+C[w]);
console.log("exact six polarized wires; fixed cubic and eight zero-fill wires verified");

```
