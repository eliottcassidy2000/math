# Eight binary shores with one silent lie take exactly twelve distinct reads

**Correction, Dec 22:** The sign balance centers the *projection of the anchor* onto the repaired path, not the anchor itself. An additional shape has the anchor one edge off the midpoint and the remaining shore attached to the anchor. The first replay below covers the on-path shapes only. [Kaczynski’s complementary exact replay](https://github.com/eliottcassidy2000/math/blob/9cb90554d495b4551f27f29b4ef4620d0502400f/research/gilbreath-eight-shore-off-path-anchor-and-four-bridge-prefix.md) rules out the extra shape even with unrestricted logical rereads, so the exact 12-read conclusion stands.

This is the complete graph signed-bit-difference query model with a known zero anchor and no physical chord reread. Twelve suffice by [the delayed-anchor strategy](https://github.com/eliottcassidy2000/math/blob/25ff4b16dd71372f2879cdbbab1bda011e19342f/research/gilbreath-binary-shore-one-lie-unanchored-first-path.md). Here is an exact exclusion of eleven, extending [the tree-first exclusion](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gilbreath-one-lie-unanchored-tree-first-exact-capacity.md) to fully interleaved protocols.

## Reduction

The [two-constant bridge bound](https://github.com/eliottcassidy2000/math/blob/7fe43f1f18a72352738a95ca48db0afaf1f6d79e/research/euler-gilbreath-one-lie-two-constant-tapes-exact-budget.md) forces exactly two closures on the zero transcript, repairing six and two bridges respectively. Contract every edge of the final graph before the second closure except the two surviving bridges. The resulting three components give two free bits and the fixed anchor. All queries within those blocks are constant, including the first closure. If zero or one surviving bridge has been read by the first closure, there are respectively four or three queries left. This would solve the two-bit game in four from scratch or in three after its first query returned zero, even allowing logical rereads. Both are impossible: the exact recursion below with repeated logical queries checks the latter for both possible query types, and the former follows by giving zero to the first query.

    const code = [[0,0],[1,0],[0,1],[1,1]];
    const cols = [([x,y])=>x, ([x,y])=>y, ([x,y])=>y-x];
    function solve(C,D,k){
      if(new Set([...C,...D]).size<=1)return true;
      if(!k)return false;
      return cols.some(g=>[-1,0,1,2].every(a=>solve(
        C.filter(i=>g(code[i])===a),
        [...D.filter(i=>g(code[i])===a),...C.filter(i=>g(code[i])!==a)],k-1)));
    }
    for(const q of [0,2]){
      const X=[0,1,2,3], g=cols[q];
      if(solve(X.filter(x=>g(code[x])===0),X.filter(x=>g(code[x])!==0),3))
        throw Error("two-bit lower bound");
    }

Thus all eight joins precede both closures. The first closure repairs a six-edge path, and the projection of the anchor must sit at its center (otherwise one sign produces four bridge cuts plus the zero tape, too many for two binary comparisons). If the anchor is on the path, each remaining bridge connects one extra leaf directly to that path: otherwise the anchor is at an endpoint, not the middle, of the final two-bridge path after contracting the six repaired edges. The closing chords are therefore fixed by the shape: one between the path ends, one between the leaves. Order the leaves arbitrarily and enumerate their attachment indices 0<=a<=b<=6. This covers every on-path shape, with no fixed order of joins assumed. See the correction above for the off-path case.

## Exact replay

The masks C,D encode clean and already-spent tapes. Each first nonzero report branches to the unrestricted adaptive minimax with all physically unread chords. The all-zero prefix is order-independent for a fixed set of queried tree edges, so a separate subset recursion enumerates all eight-join orders. Reports outside the physical alphabet share one branch. The pruning uses two necessary facts: two clean tapes require at least three additional comparisons, and a clean tape and a spent tape cannot be separated in one comparison. Both follow by sending a report compatible with each. No other shortcut is used.

```js
function survey(){
const n=8,K=256,U=(1n<<256n)-1n,e=[],idx={};const single=x=>!(x&(x-1n));
for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){let a=[0n,0n,0n];for(let x=0;x<K;x++)a[1+(i?((x>>(i-1))&1):0)-((x>>(j-1))&1)]|=1n<<BigInt(x);idx[i+','+j]=e.length;e.push(a);}
const E=(a,b)=>idx[[a,b].sort((a,b)=>a-b).join(',')],bit=e.map((_,i)=>1n<<BigInt(i));let calls=0;const cache=new Map();
function ok(C,D,used,t){
if(single(C|D))return true;if(!t||t===1&&C||t===2&&!single(C))return false;
const key=(C<<300n)|(D<<44n)|(used<<4n)|BigInt(t);if(cache.has(key))return cache.get(key);calls++;
for(let i=0;i<e.length;i++)if(!(used&bit[i])){
const a=e[i];let g=true;for(const z of [1,0,2]){const A=a[z],c=C&A,d=(D&A)|(C&(U^A));if((c|d)&&!ok(c,d,used|bit[i],t-1)){g=false;break;}}
if(g&&(!C||ok(0n,C,used|bit[i],t-1))){cache.set(key,true);return true;}
}cache.set(key,false);return false;}
const path=[1,2,3,0,4,5,6],pe=path.slice(1).map((v,i)=>E(path[i],v)),ce=E(1,6),de=E(7,8);
let rows=[];
for(let a=0;a<7;a++)for(let b=a;b<7;b++){
const es=[...pe,E(path[a],7),E(path[b],8)];
const prefix=mask=>{let C=U,D=0n,used=0n;for(let i=0;i<8;i++)if(mask>>i&1){let j=es[i],A=e[j][1];D=(D&A)|(C&(U^A));C&=A;used|=bit[j];}return [C,D,used];};
function pass(C,D,used,i,t){return [0,2,3].every(z=>{const A=e[i][z]??0n,c=C&A,d=(D&A)|(C&(U^A));return !(c|d)||ok(c,d,used|bit[i],t);});}
const [C,D,used]=prefix(255),A=e[ce][1],c=C&A,d=(D&A)|(C&(U^A));
if(!pass(C,D,used,ce,2)||!pass(c,d,used|bit[ce],de,1)){rows.push([a,b,"closing fail"]);continue;}
let survivors=[];for(let j=0;j<8;j++){const [x,y,u]=prefix(255^(1<<j));if(pass(x,y,u,es[j],3))survivors.push(j);}
if(!survivors.length)continue;let memo=new Map([[255,true]]);function Z(mask){if(memo.has(mask))return memo.get(mask);const [x,y,u]=prefix(mask),t=10-mask.toString(2).replaceAll('0','').length;for(let j=0;j<8;j++)if(!(mask>>j&1)&&Z(mask|1<<j)&&pass(x,y,u,es[j],t)){memo.set(mask,true);return true;}memo.set(mask,false);return false;}const v=Z(0);if(v){let m=0,W=[];while(m!==255){const [x,y,u]=prefix(m),t=10-m.toString(2).replaceAll('0','').length;let j=es.findIndex((e,j)=>!(m>>j&1)&&Z(m|1<<j)&&pass(x,y,u,e,t));W.push(es[j]);m|=1<<j;}return {a,b,W,calls};}
}
return {rows,calls};}
if(survey().a!==undefined)throw Error("eleven-read policy found");
```

The packed-key replay visits 5,358,199 nonterminal states. None of the 28 attachment pairs admits eleven reads; 15 are eliminated already at the eighth join and the other 13 fail the join-order recursion. This settles the first exceptional size, not the higher endpoint sequence and not prime adjacency.
