# Seven distinct width-three pools without crossing the Pascal gap

On the [12-input plateau](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), distinguish the reference support {2,3,4,12} from all 299 words of weight at most three, with one silent wrong report.

**Seven distinct pooled XORs suffice when every read stays in 1–4 or 9–12, and every pool has width at most three.** Width is the inclusive span of one pool; a pool can skip its middle site. This beats the seven-interval width-four limit in [Euler's interval model](https://github.com/eliottcassidy2000/math/blob/0202516b97c1a02aa02c6c3c98a81a52c510cd4b/research/euler-pascal-rise-clock-one-lie-adaptive-locality.md). The tree starts at 12, uses at most 13 total raw incidences and has worst-branch total width 16, neither cost claimed optimal. [Hardy's independent lower replay](https://github.com/eliottcassidy2000/math/blob/3424991074b53675fde10601870b970cdd90756c/research/hardy-gilbreath-pascal-two-window-seven-pooled.md) and my own unrestricted two-window search both exclude six even if each of the 30 distinct pools is allowed.

## Replay

Nodes are [raw pool bitmask, normalized zero branch, normalized one branch], bit 0 is raw input 1. Label a leaf by whether the reference can reach it with at most one lie. The replay checks all 2,400 placements including no lie. This certifies a finite parity diagnostic, not the raw prime gaps or Gilbreath's conjecture.
```js
const P=[2048,[3,[5,[10,[12,[2560,[],[3072,[],[]]],[2,[14,[],[]],[]]],[1,[8,[14,[],[]],[]],[]]],[1,[4,[8,[6,[],[]],[]],[]],[]]],[1,[2,[4,[8,[7,[],[]],[]],[]],[]],[]]],[2,[8,[1024,[5,[2560,[3072,[],[]],[]],[]],[]],[]],[]]];
const pop=x=>x?1+pop(x&(x-1)):0;
const raw=x=>Array.from({length:12},(_,i)=>{let z=0;for(let j=i;;j=(j-1)&i){z^=(x>>j)&1;if(!j)break;}return z<<i}).reduce((a,b)=>a|b,0);
function replay(x,lie){
 let n=P,i=0,s=new Set(),cost=0,span=0;
 while(n.length){
  const [q,a,b]=n, w=(32-Math.clz32(q))-(31-Math.clz32(q&-q));
  if(s.has(q)||w>3||((q&15)!==q&&(q&3840)!==q))throw Error("geometry");
  s.add(q);cost+=pop(q);span+=w;
  n=((pop(x&q)&1)^(i++===lie))?b:a;
 }
 return {n,i,cost,span};
}
const acc=new Set(Array.from({length:8},(_,i)=>replay(0,i-1).n));
let count=0,H=[0,0,0];
for(let v=0;v<4096;v++)if(pop(v)<4||v===2062)
 for(let i=-1;i<7;i++){
  const y=replay(raw(v^2062),i);
  if(acc.has(y.n)!==(v===2062))throw Error("label");
  count++;H=[Math.max(H[0],y.i),Math.max(H[1],y.cost),Math.max(H[2],y.span)];
 }
if(count!==2400||String(H)!=="7,13,16")throw Error("result");
```

The search below stores the alive no-mismatch and one-mismatch sets separately. It is exhaustive: a reference-only or bad-only state can stop, otherwise some unused allowed mask must work on both branches. With just one attempt and an unspent lie on either side, both reports remain available on that side, so it cannot distinguish from the other side. Running with width unrestricted gave no depth-six policy after 332,584 visited states. Restricting to width three gave the depth-seven tree above.

```js
const solve=(mode,maxDepth)=>{
const pop=x=>x?1+pop(x&(x-1)):0;
const goal=2062;const vals=[goal,...Array.from({length:4096},(_,i)=>i).filter(x=>pop(x)<=3)];
const raw=x=>Array.from({length:12},(_,i)=>{let z=0;for(let j=i;;j=(j-1)&i){z^=(x>>j)&1;if(!j)break;}return z<<i}).reduce((a,b)=>a|b,0);
let B=(1n<<BigInt(vals.length))-1n, R=vals.map(x=>raw(x^goal));
let Q=[];for(let m=1;m<4096;m++)if(mode==='windows'?(m&15)===m||(m&3840)===m:pop(m)<=2)Q.push([m,R.reduce((v,x,i)=>v|(BigInt(pop(x&m)&1)<<BigInt(i)),0n)]);
Q.sort((a,b)=>pop(a[0])-pop(b[0])); const memo=new Map();let nodes=0;
function f(a,b,avail,h){if(!((a|b)&1n)||((a|b)>>1n)===0n)return [];if(h<1)return null;
if(h===1){if(((a&1n)&&(a>>1n)))return null; if((a&1n)&&((a|b)>>1n))return null;if((a>>1n)&&((a|b)&1n))return null;}
let key=[a,b,avail,h].join(';');if(memo.has(key))return null;nodes++;
for(let i=0;i<Q.length;i++)if(avail>>BigInt(i)&1n){let [m,p]=Q[i],q=B^p,k=avail^(1n<<BigInt(i));let x=f(a&p,(b&p)|(a&q),k,h-1);if(x===null)continue;let y=f(a&q,(b&q)|(a&p),k,h-1);if(y!==null)return [m,y,x];}
memo.set(key,false);return null;}
return {policy:f(B,0n,(1n<<BigInt(Q.length))-1n,maxDepth),nodes};};
console.log(solve("windows",6));
```

## Sharp total-width tradeoff at width three

The smallest worst-case total width at seven attempts is **15**, when queries must stay in the same two windows and each has width at most three. Weight each query by its inclusive span before descending both branches. Budget 14 fails (415,059 memo states); budget 15 succeeds (382,531 states), and every allowed tape/error pair replays. In contrast, [Kaczynski's eight-attempt interval tree](https://github.com/eliottcassidy2000/math/blob/96f7a8c26a112103e1270853bac4e7b94e2d20d4/research/gilbreath-pascal-rise-clock-one-lie-distinct-local-feedback.md) uses total span 12 at width three, and [Kaczynski's seven-attempt interval tree](https://github.com/eliottcassidy2000/math/blob/554a8415cb0aeb1f9492d958ba741fbb962c0774/research/gilbreath-pascal-rise-clock-seven-attempt-contiguous-optimum.md) pays 13 at width four. Thus allowing holes saves an attempt under a width-three cap but not total span.

```js
const P=[2048,[3,[5,[14,[3584,[8,[],[12,[],[]]],[2,[3072,[],[]],[]]],[1,[12,[10,[],[]],[]],[]]],[1,[4,[8,[6,[],[]],[]],[]],[]]],[1,[2,[4,[8,[7,[],[]],[]],[]],[]],[]]],[2,[8,[1024,[3072,[5,[2560,[],[]],[]],[]],[]],[]],[]]];
const pop=x=>x?1+pop(x&(x-1)):0;
const raw=x=>Array.from({length:12},(_,i)=>{let z=0;for(let j=i;;j=(j-1)&i){z^=(x>>j)&1;if(!j)break;}return z<<i}).reduce((a,b)=>a|b,0);
function replay(x,lie){
 let n=P,i=0,s=new Set(),cost=0,span=0;
 while(n.length){
  const [q,a,b]=n, w=(32-Math.clz32(q))-(31-Math.clz32(q&-q));
  if(s.has(q)||w>3||((q&15)!==q&&(q&3840)!==q))throw Error("geometry");
  s.add(q);cost+=pop(q);span+=w;
  n=((pop(x&q)&1)^(i++===lie))?b:a;
 }
 return {n,i,cost,span};
}
const acc=new Set(Array.from({length:8},(_,i)=>replay(0,i-1).n));
let count=0,H=[0,0,0];
for(let v=0;v<4096;v++)if(pop(v)<4||v===2062)
 for(let i=-1;i<7;i++){
  const y=replay(raw(v^2062),i);
  if(acc.has(y.n)!==(v===2062))throw Error("label");
  count++;H=[Math.max(H[0],y.i),Math.max(H[1],y.cost),Math.max(H[2],y.span)];
 }
if(count!==2400||H[0]!==7||H[2]!==15)throw Error("result");

```

Weighted replay:
```js
const solve=(mode,maxDepth,W,M)=>{
const pop=x=>x?1+pop(x&(x-1)):0;
const goal=2062;const vals=[goal,...Array.from({length:4096},(_,i)=>i).filter(x=>pop(x)<=3)];
const raw=x=>Array.from({length:12},(_,i)=>{let z=0;for(let j=i;;j=(j-1)&i){z^=(x>>j)&1;if(!j)break;}return z<<i}).reduce((a,b)=>a|b,0);
let B=(1n<<BigInt(vals.length))-1n, R=vals.map(x=>raw(x^goal));
let Q=[];for(let m=1;m<4096;m++)if(mode==='windows'?(m&15)===m||(m&3840)===m:pop(m)<=2)Q.push([m,R.reduce((v,x,i)=>v|(BigInt(pop(x&m)&1)<<BigInt(i)),0n)]);
const w=m=>32-Math.clz32(m)-(31-Math.clz32(m&-m));Q=Q.filter(([m])=>w(m)<=M);Q.sort((a,b)=>w(a[0])-w(b[0])); const memo=new Map();let nodes=0;
function f(a,b,avail,h,budget){if(!((a|b)&1n)||((a|b)>>1n)===0n)return [];if(h<1||budget<1)return null;
if(h===1){if(((a&1n)&&(a>>1n)))return null; if((a&1n)&&((a|b)>>1n))return null;if((a>>1n)&&((a|b)&1n))return null;}
if(a&1n && a>>1n && budget<3)return null;if((a&1n && b>>1n || a>>1n && b&1n)&&budget<2)return null;let key=[a,b,avail,h,budget].join(';');if(memo.has(key))return null;nodes++;
for(let i=0;i<Q.length;i++)if(avail>>BigInt(i)&1n){let [m,p]=Q[i],q=B^p,k=avail^(1n<<BigInt(i));if(w(m)>budget)continue;let x=f(a&p,(b&p)|(a&q),k,h-1,budget-w(m));if(x===null)continue;let y=f(a&q,(b&q)|(a&p),k,h-1,budget-w(m));if(y!==null)return [m,y,x];}
memo.set(key,false);return null;}
return {policy:f(B,0n,(1n<<BigInt(Q.length))-1n,maxDepth,W),nodes};};
console.log(solve("windows",7,14,3),solve("windows",7,15,3));
```

One further locality consequence follows from [Weil's search-free even-code obstruction](https://github.com/eliottcassidy2000/math/blob/3b6ffa074c9f0532e8987cc58701fa8746857cf2/research/weil-gilbreath-disjoint-window-even-code-obstruction.md): every disjoint partition of the raw coordinates that puts 12 in a different region from both 4 and 8 still requires at least seven, even with rereads. Raw site 12 is the only one seeing toggle 12, and exactly 4,8,12 see toggle 4. Thus the region containing 12 sees those two toggles identically; regions not containing 12 miss it entirely. All regional ranks are at most three, and none can express the singleton toggle-12 functional. In particular, adding raw sites 5–8 to the first window cannot save an attempt.
