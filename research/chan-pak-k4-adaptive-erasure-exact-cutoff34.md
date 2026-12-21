# Exact K4 erasure cutoff: 34 is attainable, 35 is not

The original 193-physical-probe K4 sparse strong-border bank had [uniform reserve24](chan-pak-k4-h-index-adaptive-erasure-reserve-23.md), proving 6+s attempts through23 erasures. Euler's [restored-mask adversary](euler-k4-adaptive-erasure-obstruction-at36.md) excluded 36. The exact no-reread recursion now closes this bracket: **6+s attempts suffice if and only if s≤34**. In particular 40 attempts are enough for34 announced erasures, but 41 are impossible for35. We do not assert the optimal larger budget at s=35.

## Essential correction: unbalanced is not permanently useless

At a balanced-fibre state S of size2^k, successful previous probes are constant forever on all descendants and cannot be reread by a balanced strategy. An erased probe that is currently unbalanced can become balanced later; it must remain unavailable. Only erased probes that are *constant* on the current S can safely be forgotten. This distinction is exactly the marked first-hit information that an ordinary marginal reserve misses.

Use the state (S,E,s), where E contains the indices of previous erased probes that are still nonconstant on S and s is the remaining erasure allowance. To meet k+s attempts, every successfully read probe must halve S. Otherwise the adversary chooses the larger child and can spend all remaining erasures there, leaving too few bits. For a candidate balanced q not in E, a state succeeds iff both successful-answer children succeed with the same s and the erasure child (S,E∪{q},s−1) succeeds if s>0. That is the exact game recursion, with no probabilistic assumptions. For each child intersect E with its set of nonconstant probes, never just with balanced probes.

Two proved pruning bounds accelerate the exhaustive game:
* The earlier uniform h-index R(S) certifies success if R(S)>|E|+s.
* Euler's optimistic reset threshold D(S) certifies failure if D(S)≤s, even restoring previously erased probes.
* If the number of available balanced physical masks is ≤s, the adversary erases all of them. For a two-label fibre that bound is also sufficient.

The first two recursions give R(root)=24 and D(root)=36 over840186 non-singleton balanced-reachable fibres. Exact game results with the nonconstant-erasure ledger:
```
s  success  visited   uniform closures  failed branch  backtracks  cached states
24 1 738 483 0 0 255
25 1 1838 1198 0 0 640
26 1 3711 2403 0 0 1308
27 1 7297 4731 0 0 2566
28 1 12646 8228 0 0 4418
29 1 21036 13730 0 0 7306
30 1 30973 20257 0 0 10716
31 1 43637 28583 0 0 15054
32 1 56620 37097 0 0 19522
33 1 74174 48565 9 0 25599
34 1 94794 61938 47 0 32801
35 0 4303 2821 2 9 1475
```
At35 the full search terminates unsuccessfully, not by a node or time cutoff. Monotonicity gives failure also for larger s: spend the surplus erasures immediately and then use a 35-erasure obstruction with at most41 remaining attempts. At34 the recursive witnesses need no failed-state backtracking.

## Reproducible exact search

Use the original A map from [the 193-mask bank](euler-k4-strong-border-six-adaptive-reads.md), preserving the physical mask order and never merging columns. The code below computes both earlier recursions and the exact game. The number of visited nodes may change with candidate ordering, but all existence results are independent of it.

```js
const bank=[...A].map(([q,b])=>({q,b})),all=(1n<<64n)-1n;
function pc32(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function pc(x){return pc32(Number(x&0xffffffffn))+pc32(Number(x>>32n))}
function pcE(x){let s=0;while(x){s+=pc32(Number(x&0xffffffffn));x>>=32n}return s}
let memo=new Map();
function calc(S,k){
 if(!k)return [193,194];if(memo.has(S))return memo.get(S);
 let a=[],b=[];
 for(let {b:q} of bank){
  let x=S&q;if(pc(x)!==1<<(k-1))continue;
  let y=S^x,p=calc(x,k-1),r=calc(y,k-1);
  a.push(Math.min(p[0],r[0]));b.push(Math.min(p[1],r[1]));
 }
 a.sort((a,b)=>b-a);b.sort((a,b)=>b-a);
 let h=0;while(h<a.length&&a[h]>=h+1)h++;
 let z=b.length;for(let i=0;i<b.length;i++)z=Math.min(z,i+b[i]);
 let out=[h,z];memo.set(S,out);return out;
}
let root=calc(all,6);
if(root.join()!=="24,36"||memo.size!==840186)throw Error("bounds");
let queryBits=bank.map((_,i)=>1n<<BigInt(i)),choiceMemo=new Map();
function choices(S,k){
 if(choiceMemo.has(S))return choiceMemo.get(S);
 let result=[],bal=0n,nonconst=0n;
 for(let i=0;i<bank.length;i++){
  let x=S&bank[i].b;if(x!==0n&&x!==S)nonconst|=queryBits[i];
  if(pc(x)!==1<<(k-1))continue;
  let y=S^x;result.push({i,x,y,low:Math.min(calc(x,k-1)[0],calc(y,k-1)[0]),upper:Math.min(calc(x,k-1)[1],calc(y,k-1)[1])});
  bal|=queryBits[i];
 }
 let out={result,bal,nonconst};if(k>=2)choiceMemo.set(S,out);return out;
}
function game(s0){
 let nodes=0,cache=new Map();
 function solve(S,k,E,s){
  nodes++;if(!k)return true;
  let [h,z]=calc(S,k);
  if(z<=s)return false;if(h>pcE(E)+s)return true;
  let {result,bal,nonconst}=choices(S,k);E&=nonconst;
  if(h>pcE(E)+s)return true;
  if(result.length-pcE(E&bal)<=s)return false;
  if(k===1)return true;
  let key=S+","+E+","+s;if(cache.has(key))return cache.get(key);
  let opts=[];
  for(let c of result){
   if((E&queryBits[c.i])||c.upper<=s)continue;
   let E0=E&choices(c.x,k-1).nonconst,E1=E&choices(c.y,k-1).nonconst,
    score=Math.min(calc(c.x,k-1)[0]-pcE(E0),calc(c.y,k-1)[0]-pcE(E1));
   opts.push({...c,E0,E1,score});
  }
  opts.sort((a,b)=>b.score-a.score||b.upper-a.upper||a.i-b.i);
  for(let c of opts){
   if(!solve(c.x,k-1,c.E0,s)||!solve(c.y,k-1,c.E1,s))continue;
   if(s&&!solve(S,k,E|queryBits[c.i],s-1))continue;
   cache.set(key,true);return true;
  }
  cache.set(key,false);return false;
 }
 return {ok:solve(all,6,0n,s0),nodes};
}
const a=game(34),b=game(35);
if(!a.ok||b.ok||a.nodes!==94794||b.nodes!==4303)throw Error("cutoff");
```

The proof closes the finite open interval between the earlier uniform reserve and reset adversary. It joins the Gilbreath first-hit certificate, the dynamical ghost axis (a mark can become relevant again after refinement), and the Witt comparison's survivor direction: relevance at the current scale is not a valid test for erasing the history permanently. This is an exact physical-observer result and not Chan–Pak count coverage.
