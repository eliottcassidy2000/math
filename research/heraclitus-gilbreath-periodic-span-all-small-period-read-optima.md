# All small-period span-bit read budgets

[Parmenides's span histograms](https://github.com/eliottcassidy2000/abstract-structures/blob/f34c0550186964b0e66dedaa404ec0c14b181d96/concepts/local-update-global-read/gilbreath-twelve-read-coarse-span-window.md) prove that period 13 is the first that can retain the 12-read optimum. This determines the *minimum number of row reads* at every smaller period, on the 7-wheel and with no other span information:
```
period q :   2  3  4  5  6  7  8  9 10 11 12 13
row reads:  15 14 14 15 14 14 14 13 15 13 14 12
```
These counts are for a trusted bit and noiseless row reads. The two target tapes agree on all permitted reports, so their accepting path in any adaptive strategy is itself a valid fixed bank and the counts also apply with feedback. Congruence-admissible tapes are not consecutive-prime examples.

## Why this is an optimization over *all* period-q bits

Any accepted report at the targets also accepts the entire congruence class 292 mod q. Thus the most selective possible accepted tape set is the single class, tested here. The span is even, so periods 2, 6, 10 are equivalent on the allowable tape domain to periods 1, 3, 5 respectively. Increasing a period numerically need not save a read: period 9 needs thirteen, while period 10 needs fifteen. Increasing it by divisibility can only help.

The upper banks for the nontrivial calculations are listed here:
```
3 : 1,3,9,10,12,14,15,16,26,28,31,34,38,42
4 : 1,3,7,10,12,14,15,16,25,28,31,34,38,42
5 : 2,3,9,10,12,18,19,22,23,26,30,31,36,41,42
7 : 1,3,4,8,10,15,16,18,26,28,31,33,36,42
8 : 1,3,7,10,12,14,15,16,25,28,31,34,38,42
9 : 0,1,10,12,14,15,16,26,28,31,34,38,42
11 : 1,3,10,12,14,15,16,26,28,31,34,38,42
12 : 1,3,7,10,12,14,15,16,25,28,31,34,38,42
```
For the lower bounds start with the 21 necessary mismatch supports from [Weil's exact-span proof](https://github.com/eliottcassidy2000/math/blob/8f84ad8018f559d4b8f2bfe6f9f7ebff6bac1f0c/research/weil-gilbreath-trusted-span-optimal-twelve-row-reads.md), which are necessary for every period because span 292 is always included. For each candidate bank ask the prefix oracle for a rival in the accepted congruence class. If one exists, add its mismatch support to the hitting-set constraints; if not, the candidate works. A list of pairwise disjoint unhit supports larger than the remaining read budget certifies that branch impossible. The replay also reuses every earlier witness whose span is in the current congruence class. Every added set is necessary because it comes from an actual full rival; the search only prunes when a necessary constraint fails. A certificate of impossibility at budget 14 together with Weil's unconditional 15-read upper bound proves the 15 entries. The lower bound of 12 itself is independent of the modulus, and through 12 the known span lists rule out a 12-read bank.

## Replay

The representation and digit transition are unchanged from [the 59-bank census](https://github.com/eliottcassidy2000/math/blob/0322201a6ae52af1069fd537860eca3373b99a77/research/heraclitus-gilbreath-all-optimal-fifteen-third-row-banks.md). The sole semantic change to its rival oracle is at the completed tape, where the congruence class is checked. All computation uses exact integers.
```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const E=[[10],[1,2],[8,12],[14,18],[15,19],[16,18],[38,42],[41,42],[27,28,30],[31,37,39],[6,16,23,24],[23,24,25,26],[25,26,29,30],[31,32,35,36],[31,34,38,39],[32,33,34,35,36],[36,37,38,40,41],[6,16,20,24,25,26,27,29],[32,33,34,35,37,38,40,41],[4,9,11,13,14,15,23,25,26,27,28],[3,4,5,11,13,14,16,17,19,25,26,27,28]];
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const G=diff(O).map((_,i)=>(O[i+1]-O[i])/2), W=diff(diff(diff(G)));
const bit=i=>1n<<BigInt(i), F=E.map(e=>e.reduce((m,i)=>m|bit(i),0n));
const T=new Uint8Array(6**4);
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++)for(let d=1;d<=5;d++)
 T[216*a+36*b+6*c+d]=diff(diff(diff([a,b,c,d])))[0];
const order=G.map(a=>[a,...[1,2,3,4,5].filter(b=>b!==a)]);
function rival(m,q){
 const pin=W.map((_,i)=>(m&bit(i))!==0n), g=[];
 let mismatch=0n,span=0;
 function go(s,m3,m5,m7,changed){
  const L=g.length;
  if(L===46){
   if(!changed||(s-292)%q!==0)return false;
   for(let i=0;i<W.length;i++)if(T[216*g[i]+36*g[i+1]+6*g[i+2]+g[i+3]]!==W[i])
    mismatch|=bit(i);
   if(mismatch)span=s;return mismatch!==0n;
  }
  const h=L<3?0:216*g[L-3]+36*g[L-2]+6*g[L-1];
  for(const a of order[L]){
   if(L>=3&&pin[L-3]&&T[h+a]!==W[L-3])continue;
   const y=s+2*a,u=m3|(1<<(y%3)),v=m5|(1<<(y%5)),w=m7|(1<<(y%7));
   if(u===7||v===31||w===127)continue;
   g.push(a);if(go(y,u,v,w,changed||a!==G[L]))return true;g.pop();
  }
  return false;
 }
 go(0,1,1,1,false);return [mismatch,span];
}

const bits=Array.from({length:43},(_,i)=>bit(i));
const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n};
const prev=[];
function choose(S,k){
 const memo=new Set();
 function go(m,left){
  if(memo.has(m))return null;memo.add(m);
  const U=S.filter(x=>!(m&x.b));
  if(!U.length)return m;
  if(!left)return null;
  let used=0n,n=0;
  for(const x of U)if(!(used&x.b)){used|=x.b;if(++n>left)return null}
  for(const x of bits)if(U[0].b&x){const y=go(m|x,left-1);if(y!==null)return y}
  return null
 }
 return go(0n,k)
}
const got=[];
for(const q of [3,4,5,7,8,9,11,12]){
 const S=[...new Set(F.concat(prev.filter(x=>(x.span-292)%q===0).map(x=>x.b)))].map(b=>({b,k:pop(b)}));
 let budget=15;
 for(let w=13;w<=14;w++){
   while(true){
    S.sort((a,b)=>a.k-b.k);
    const m=choose(S,w);if(m===null)break;
    const [bad,span]=rival(m,q);if(!bad){budget=w;break}
    prev.push({b:bad,span});S.push({b:bad,k:pop(b)});
   }
   if(budget!==15)break;
 }
 got.push(budget);
}
if(String(got)!=="14,14,15,14,14,13,13,14")throw Error(String(got));
```
