# Width-thirteen Gilbreath four-grams: every fixed modulus is blind, but gap nine suffices exactly

**PROVED in the wheel-admissible tape model.** For positive integer half-gap words of length 13, supply both four-letter ends and the directed four-gram multiset. A single exact read of gap **9** determines first leading-one failure depth, even if candidate words may use independent starts at each prime. In contrast, for **every** modulus M, two words with different answers can have the same record and the same entire mod-M gap transcript, even with a common permitted start at every prime. Zero reads already fail at this width, by the [sharp width proof](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md). Thus one exact named read versus a frozen residue bank is a real distinction, not just a poor choice of five-wheel bit. This extends [the five-wheel bit collision](https://github.com/eliottcassidy2000/math/blob/29f5750e9f4691751343e964c58f7bd55a78960f/research/heraclitus-gilbreath-width-thirteen-five-wheel-bit-collision.md).

## Every preassigned residue alphabet fails

Let E=(2,4,8), and concatenate after (1,E) either (16,E,x,E,3) or (x,E,16,E,3). The directed four-gram path sits at the three-letter vertex E after the common prefix. The two four-edge excursions labeled (16,E) and (x,E) close there, so commuting them fixes the inventory and both ends. Choose x=16+t M P with t≥1 and P=3·5·7·11·13·17·19·23. The two tapes are then identical at every position modulo M and, at the primes dividing P, reduce to the collapsed tape x=16. Its cumulative offsets in half-gap units are
`0,1,3,7,15,31,33,37,45,61,63,67,75,78`;
the occupied counts at those eight primes are 2,4,6,8,10,10,12,13, respectively. At p≥29 the union has at most 28 sites, and full gaps are even, so both tapes pass every wheel with a common start. Using a least common multiple in place of M defeats any finite bank of preassigned modular queries, even if all residue addresses are read.

The first tape starts (1,2,4,8,16,2,4), whose successive leading entries are (1,1,1,1,1,1,3), so it fails at depth 6. On the second tape the right edge of the common prefix is (8,4,2,1); appending x>16 gives x−15>1 and failure at depth 4. The delays do not depend on how large a modulus the observer chooses. A gap-adapted modulus selected *after* seeing the actual integer record is not ruled out.

## Why the exact ninth gap suffices

The four-gram histogram determines the multiset of the five hidden letters by weighted single-letter counts: every hidden position occurs in exactly four windows, and the exposed contributions are known. Enumerate their permutations. Cancel unchanged window occurrences, match the remaining windows bijectively, and impose the four coordinate equalities per matched window. This covers every concrete pair. To prove sufficiency, force equality at gap 9 before matching. Two distinct symbolic classes may take the same value, so any further equality coarsening is allowed, with no extra case split. Skip resulting pairs whose words are forced to coincide.

A failure-depth disagreement must share a live four-letter prefix. By the small wheels its only possibilities are (1,2,4,6) and (1,2,4,8). Orient the pair with the later failure first. Its prefix through and including the first changed position must remain live, because the two leading rows were identical before that position. For each successive appended value the right-edge absolute fold is inverted by taking d±v at each level, starting from 1, keeping nonnegative intermediates and positive appended entries. This lists every possible literal live prefix without limiting the remaining letter sizes. The modulo 3 through 23 screens only require each member individually to miss a residue. There are 168 symbolic equality patterns with equality forced at gap 9, and none survive these necessary filters. Without forcing that equality, 12 ordered (pattern, prefix assignment) cases survive, a check that the sieve does not empty the entire problem. This is sufficient for depth, not a claim that gap 9 always reconstructs the whole tape.

**Scope.** The obstruction is to static modular summaries, as opposed to an addressed integer measurement. Nothing here produces two actual consecutive-prime windows or a failure on the Gilbreath wall anchored at 2.


## Exact replay

```js
function shapes(equalNine=false){
const k=4,w=13,idx=Array.from({length:w},(_,i)=>i), out=new Map(),B=idx.slice();
function run(){
const d=idx.slice(0,10).filter(l=>B.slice(l,l+4).some((x,i)=>x!==l+i));
if(!d.length)return;
const p=idx.slice(),undo=[];
function root(i){while(p[i]!==i)i=p[i];return i}
function join(i,j){i=root(i);j=root(j);if(i===j)return true;if(i<4&&j<4)return false;if(j<4)[i,j]=[j,i];undo.push(j);p[j]=i;return true}
function walk(i,mask){
if(i===d.length){const m=new Map(),A=idx.map(x=>{const j=root(x);if(!m.has(j))m.set(j,m.size);return m.get(j)}),C=B.map(x=>A[x]);if(A.some((a,j)=>a!==C[j]))out.set(A.join()+"/"+C.join(),[A,C,m.size]);return}
for(let j=0;j<d.length;j++)if(!(mask>>j&1)){
const s=undo.length;let ok=true;
for(let t=0;t<4;t++)if(!join(d[i]+t,B[d[j]+t])){ok=false;break}
if(ok)walk(i+1,mask|1<<j);
while(undo.length>s){const z=undo.pop();p[z]=z}
}}
if(!equalNine||join(8,B[8]))walk(0,0)
}
function perm(i){if(i===9)return run();for(let j=i;j<9;j++){[B[i],B[j]]=[B[j],B[i]];perm(i+1);[B[i],B[j]]=[B[j],B[i]]}}
perm(4);return [...out.values()]
}
function pre(w){
 let R=[],a=w.slice();while(a.length){R.push(a.at(-1));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 let S=new Set([1]);for(let d of R.reverse()){const T=new Set;for(let x of S){T.add(d+x);if(d>=x)T.add(d-x);}S=T}return [...S].filter(x=>x>0).map(x=>[...w,x]);}
function wheel(A,B,V,p,joint,pred){
 const v=V.map(x=>x===null?-1:x%p),full=(1<<p)-1;
 function mask(w){let x=0,m=1;for(let i of w){x=(x+v[i])%p;m|=1<<x;}return m}
 function walk(i){if(i===v.length){if(pred&&!pred(A,B,v))return false;const a=mask(A),b=mask(B);return joint?(a|b)!==full:a!==full&&b!==full}
 if(v[i]>=0)return walk(i+1);for(let a=0;a<p;a++){v[i]=a;if(walk(i+1)){v[i]=-1;return true}}v[i]=-1;return false}
 return walk(0);}
function screen(Q){
 const all=[];let layers={4:[[1,2,4,6],[1,2,4,8]]};for(let i=5;i<=9;i++)layers[i]=layers[i-1].flatMap(pre);
 for(const [A,B,n] of Q){
 const j=A.findIndex((x,i)=>x!==B[i])+1;
 for(const w of layers[j]){
 const V=Array(n).fill(null);let ok=true;for(let i=0;i<w.length;i++){const q=A[i],x=w[i];if((V[q]!==null&&V[q]!==x)){ok=false;break}V[q]=x}
 if(ok&&[3,5,7,11,13,17,19,23].every(p=>wheel(A,B,V,p,false)))all.push({A,B,V,j,same5:wheel(A,B,V,5,false,(A,B,v)=>A.every((x,i)=>v[x]===v[B[i]]))});}}
 return all;}

const assert=(x)=>{if(!x)throw Error("replay")};
const P=shapes(), S=screen(P);
assert(P.length===505&&S.length===12);
assert(shapes(true).length===168&&screen(shapes(true)).length===0);
function words(x){return [[1,2,4,8,16,2,4,8,x,2,4,8,3],[1,2,4,8,x,2,4,8,16,2,4,8,3]]}
function record(a){return JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()])}
function depth(a){let d=0;while(a.length&&a[0]===1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));d++}return d}
for(const p of [3,5,7,11,13,17,19,23]){
 let t=0;assert(new Set([0,...words(16)[0].map(x=>t=(t+x)%p)]).size<p);
}
const [a,b]=words(61);
assert(record(a)===record(b)&&depth(a)===6&&depth(b)===4);
```
