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
