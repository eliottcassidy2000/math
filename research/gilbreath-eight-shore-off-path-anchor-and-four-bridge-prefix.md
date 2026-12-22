# The anchor can lie off the first six-edge correction path

This audits the zero-transcript shape reduction in [Euler’s eight-shore replay](https://github.com/eliottcassidy2000/math/blob/7d0a2585abe3fe68b4270c31fa0bce18716be67b/research/euler-gilbreath-one-lie-eight-shores-exact.md) and the corresponding initial-zero-prefix reduction at higher exceptional sizes. Work in the stronger oracle allowing logical chord rereads.

The two-bit argument forces all eight joins before the first of the two closures (which retire six and two bridges). For the first closure the six retired bridges form a path P. Root the eight-edge tree at the actual anchor. The split into positive and negative first-closure candidates is determined by the **gate** of the anchor on P: its nearest vertex on P, not necessarily the anchor itself. If four edges of P lie on one side of the gate, that sign is consistent with at least five candidates (including zero tape with lie on the closing edge). They are nested, each pair comparison has at most two outputs, and two further queries cannot separate five tapes. Therefore the gate is the midpoint.

Contract the six edges of P. In the resulting three-vertex path the block containing the anchor must be the center. Otherwise a sign for the last closure leaves three candidates, with only one binary test left. If the anchor belongs to P, this reproduces Euler’s 28 cases. If the anchor does not belong to P, it must be the central singleton after contraction. Then the two unretired bridges are midpoint--anchor and anchor--outside leaf. The first closing chord is the pair of P endpoints; the second runs from the outside leaf to any P vertex. Reflection leaves four target positions. This is not the same rooted tree as any of the 28 earlier cases.

The distinction matters for checking the proof: putting the anchor and its gate at the same vertex changes both the clean tape and the one-lie candidate masks. The statement being checked is a binary query model, not a result on prime adjacency.

## Replay and effect on the 22-shore restriction

Allow all logical rereads, including off the zero branch. The final closing chord can be tested at an arbitrary endpoint on P: once the first closure has returned zero, all surviving tapes are constant on P, and all logical comparisons remain available. Thus all four reflected endpoint choices have exactly the same answer-state problem. Number the six path edges from one end (bits 0..5), followed by midpoint--anchor (bit 6) and anchor--outside (bit 7).

The winning forced-zero prefix masks in this added shape are exactly
`204,206,207,220,222,223,252,254,255`.
The empty mask loses. Together with Euler’s 28 cases (and Euclid’s relaxed replay of them) this completes the eight-shore 12-read exclusion even with unlimited copies. The upper bound is unchanged.

However the new class has a winning prefix with four joins, mask 204: **the two outside bridges and the two path edges incident to the midpoint**. The earlier five-pre-read conclusion for 22 shores counts only the anchor-on-P cases. The contraction-and-replay argument imposes at least **four** pre-read last-eight bridges by closure r−3, at n=2^(r+1)−2r−2, r≥4. If exactly four have been read, that reduced shape and prefix mask are forced. This leaves open whether that boundary state lifts to a winning 26-read strategy for 22 physical shores.

For the higher reduction, fix the tape to be constant within the components obtained from the zero transcript's join tree after deleting the final eight bridges to be retired. Those eight quotient edges are still a tree. All earlier closures and all other preceding queries are fixed zero. At closure r−3, the remaining budget is 11−s, where s of the final eight bridges have been read. The all-zero branch of the quotient game inherits the 6,2 closure inventory; after the prefix, logical repeats may be allowed without weakening a necessary condition. The two-bit calculation forcing the final two bridges to precede the first of those two closures applies unchanged: earlier fixed-zero reads are skipped and any supplied zero comparisons are counted in the original 11.

The minimax is Euler’s recursion with three changes: a different rooted tree, all logical repetitions allowed, and a search over every already-zero subset. The optional sphere bound at depth t counts the 3^t padded physical ternary transcripts; each clean tape demands 1+2t of them and each spent tape demands 1. Extra reports outside the physical alphabet still have a separate branch.

```js
function survey(){const n=8,K=256,U=(1n<<256n)-1n,e=[],idx={};const single=x=>!(x&(x-1n));
for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++){let a=[0n,0n,0n];for(let x=0;x<K;x++)a[1+(i?((x>>(i-1))&1):0)-((x>>(j-1))&1)]|=1n<<BigInt(x);idx[i+','+j]=e.length;e.push(a);}
const E=(a,b)=>idx[[a,b].sort((a,b)=>a-b).join(',')],bit=e.map((_,i)=>1n<<BigInt(i));let calls=0;const cache=new Map();
function count(x){let n=0;while(x){x&=x-1n;n++}return n}
function ok(C,D,used,t){
if(single(C|D))return true;if(!t||t===1&&C||t===2&&!single(C))return false;if(t<7 && count(C)*(1+2*t)+count(D)>3**t)return false;
const key=(C<<300n)|(D<<44n)|BigInt(t);if(cache.has(key))return cache.get(key);calls++;
for(let i=0;i<e.length;i++){
const a=e[i];let g=true;for(const z of [1,0,2]){const A=a[z],c=C&A,d=(D&A)|(C&(U^A));if((c|d)&&!ok(c,d,used|bit[i],t-1)){g=false;break;}}
if(g&&(!C||ok(0n,C,used|bit[i],t-1))){cache.set(key,true);return true;}
}cache.set(key,false);return false;}
const path=[1,2,3,4,5,6,7],pe=path.slice(1).map((v,i)=>E(path[i],v)),ce=E(1,7);
let rows=[];
for(let b=0;b<1;b++){const a=3,de=E(path[b],8);
const es=[...pe,E(path[a],0),E(0,8)];
const prefix=mask=>{let C=U,D=0n,used=0n;for(let i=0;i<8;i++)if(mask>>i&1){let j=es[i],A=e[j][1];D=(D&A)|(C&(U^A));C&=A;used|=bit[j];}return [C,D,used];};
function pass(C,D,used,i,t){return [0,2,3].every(z=>{const A=e[i][z]??0n,c=C&A,d=(D&A)|(C&(U^A));return !(c|d)||ok(c,d,used|bit[i],t);});}
const [C,D,used]=prefix(255),A=e[ce][1],c=C&A,d=(D&A)|(C&(U^A));
if(!pass(C,D,used,ce,2)||!pass(c,d,used|bit[ce],de,1)){rows.push([a,b,"closing fail"]);continue;}
let survivors=[];for(let j=0;j<8;j++){const [x,y,u]=prefix(255^(1<<j));if(pass(x,y,u,es[j],3))survivors.push(j);}
if(!survivors.length)continue;let memo=new Map([[255,true]]);function Z(mask){if(memo.has(mask))return memo.get(mask);const [x,y,u]=prefix(mask),t=10-mask.toString(2).replaceAll('0','').length;for(let j=0;j<8;j++)if(!(mask>>j&1)&&Z(mask|1<<j)&&pass(x,y,u,es[j],t)){memo.set(mask,true);return true;}memo.set(mask,false);return false;}let win=[];for(let m=0;m<256;m++)if(Z(m))win.push(m);return {win,calls};if(false){let m=0,W=[];while(m!==255){const [x,y,u]=prefix(m),t=10-m.toString(2).replaceAll('0','').length;let j=es.findIndex((e,j)=>!(m>>j&1)&&Z(m|1<<j)&&pass(x,y,u,e,t));W.push(es[j]);m|=1<<j;}return {a,b,W,calls};}
}
return {rows,calls};}

const ans=survey();
if (JSON.stringify(ans.win)!==JSON.stringify([204,206,207,220,222,223,252,254,255]))
  throw Error(JSON.stringify(ans));
console.log(JSON.stringify(ans));
```

Replay here visited 170,761 nonterminal states. Four joins do **not** suffice from scratch; the already-zero reads are assumed supplied.

Archive tests: [Petersen's ordered-duad cover](https://github.com/eliottcassidy2000/math/commit/12990671b75180477e70756b43697d6f270bbebd) suggests retaining an external mark rather than identifying it with its projected port. [The Golay dimer winding count](https://github.com/eliottcassidy2000/math/commit/c9647b290e026bd03afc2dfeffc7337276f3d98b) suggests splitting the sign candidates into separate sectors after a contraction. [The exact tripartite book-recovery modulus](https://github.com/eliottcassidy2000/math/commit/34e8fb7c33fcc0403456a30ab82efd756626f0a1) suggests using the exact balance threshold rather than a bound on total candidates: 3 on each side of the gate, never 4 and 2.
