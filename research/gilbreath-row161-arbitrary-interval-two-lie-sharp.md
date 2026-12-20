# Even exact interval sums need nine attempts against two wrong answers

For the actual two-million-gap row-161 certificate, with the ten inherited tests fixed and no raw gap or endpoint read, the [seven-cut strategies](https://github.com/eliottcassidy2000/math/blob/1e39fcc500f8b2ae16694775a2b9574b139239b6/research/gilbreath-two-million-seven-cut-adaptive-mixed-faults.md) need **nine attempts for two wrong answers** and **eight attempts for one wrong answer plus two announced erasures**. With **two wrong answers plus one announced erasure**, or **one wrong answer plus three announced erasures**, the sharp budget is **ten attempts**. These are now lower bounds even allowing arbitrary interval endpoints anywhere on the tape and allowing every answer to return the **whole exact integer interval sum**. The upper bounds still use only bits. The no-reread rule is physical, so two distinct intervals of the same response type may both be asked.

## Global witness table rather than a restriction on queries

Use [Gauss's 52 actual bad tapes](https://github.com/eliottcassidy2000/math/blob/9d5779109226219bac7627d8ca75788327a1e685/research/gauss-gilbreath-two-million-distinct-interval-one-lie-one-erasure.md), with every block outside the same three replayed path-choice blocks fixed to its true option. Every cut outside those block interiors has displacement zero on these particular witnesses. Inside are exactly the eight named active cuts with the displacement table in the replay below. Retaining only these 52 tapes is a relaxation for a lower bound; we are not assuming all bad tapes are of that form.

Subtract the true tape's reference sum from each answer. On this witness family an interval's exact deviation is twice a difference of two entries of the displacement table. Thus an arbitrary interval has either two named active endpoints, one named active and one neutral endpoint, or identical zero response on all retained tapes. A pair of active endpoints gives exactly one physical interval. Grant arbitrarily many neutral cuts (capacity nine per neutral response type is already enough at the budgets tested). This relaxes arbitrary placements but never duplicates a physical active–active pair. Group probes with the same partition of the 52 bad tapes and the same truth class; nonzero numeric output names may be relabeled within any individual probe. The resulting 36 nonconstant response types suffice for a global lower bound.

## Exact adaptive search

The state stores the bad tapes that have used zero, one, or two wrong reports; the remaining lies allowed for the marked true tape; remaining announced erasures; unused probe capacity; and remaining attempts. On a truthful class keep the corresponding candidate slice, and on a different class promote its lie count by one. For exact reports, keep all actual numeric response classes and one extra empty class (any numeric answer outside those classes). Once the marked true tape is impossible, reject. Once the bad set is empty, certify. With a true-tape budget of a more lies, a bad tape allowing b more, and e erasures left, at least a+b+e+1 attempts are necessary to distinguish those two jointly feasible hypotheses. This holds even adaptively: erase up to e distinguishing answers and split up to a+b remaining disagreements between the two transcripts. An interval with constant zero on all remaining bad tapes can be skipped since the honest zero branch preserves the ambiguity and consumes an attempt.

The exhaustive search rules out depth seven for one wrong plus two erasures, depth eight for two wrong answers, and depth nine in both of the ten-attempt regimes, with respectively 1,860, 115,216, 23,460, and 555,778 nonterminal cache misses in this implementation. The seven-cut bit strategies attain the next depths: for both ten-attempt cases, the additional upper replay below runs the previously published bit recurrence at the corresponding budgets. This closes the gap between the earlier four-witness relaxation (which allowed depth eight for two wrong answers) and the actual 52-tape witness geometry. The extra obstruction is not resolved by returning a more precise sum. This is a marked finite row-161 guarantee, not a universal optimal observer for later prefixes.

```js
const audit = ()=>{
const rows=[[-1,[0]],[0,[0,-1]],[1,[0,-1,-1,-1]],[1,[0,-1,-1,0]],[1,[0,-1,0,0]],[2,[0,0,0,1,1,1,1,1]],[2,[0,0,0,1,1,0,0,0]],[2,[0,1,1,1,1,0,1,1]],[2,[0,1,0,1,0,0,1,0]]];
const P=[];for(let a=0;a<2;a++)for(let b=0;b<4;b++)for(let c=0;c<8;c++)if(a===1||b===1||((b===0||b===2)&&c>=2))P.push([a,b,c]);
const full=(1n<<52n)-1n;
const Q=new Map;
for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
 let masks=new Map;
 for(let k=0;k<P.length;k++){const d=w=>rows[w][1][rows[w][0]<0?0:P[k][rows[w][0]]];const z=d(j)-d(i);masks.set(z,(masks.get(z)??0n)|(1n<<BigInt(k)));}
 const y=masks.get(0)??0n;if(y===full)continue;
 const others=[...masks].filter(([z])=>z!==0).map(([,m])=>m).sort((a,b)=>a<b?-1:a>b?1:0);
 const key=[y,...others].join(),q=Q.get(key)??{y,others:[...others,0n],cap:0};
 q.cap=i===0?9:Math.min(9,q.cap+1);Q.set(key,q);
}
const T=[...Q.values()],pow=T.map((_,i)=>1n<<BigInt(4*i));
const U=T.reduce((u,q,i)=>u+BigInt(q.cap)*pow[i],0n);
function run(L,E,D){
const seen=new Set;let calls=0;
function w(b0,b1,b2,a,e,u,t){
 const all=b0|b1|b2;
 if(!all)return true;
 if(t<a+e+1+(b0?L:b1?L-1:L-2))return false;
 const key=[b0,b1,b2,a,e,u,t].join(); if(seen.has(key))return false;
 calls++;
 for(let i=0;i<T.length;i++)if(u/pow[i]%16n){
  const {y,others}=T[i],v=u-pow[i];
  if(!(all&(full^y)))continue;
  function q(m,h){const x=full^m;return w(b0&m,(b1&m)|(b0&x),L===2?((b2&m)|(b1&x)):0n,h,e,v,t-1);}
  if(!q(y,a))continue;
  if(a&&!others.every(m=>q(m,a-1)))continue;
  if(e&&!w(b0,b1,b2,a,e-1,v,t-1))continue;
  return true;
 }
 seen.add(key);return false;
}
return [w(full,0n,0n,L,E,U,D),calls];
}
const r=[];for(const [l,e,d] of [[1,2,7],[2,0,8],[2,1,9],[1,3,9]]){const x=[l,e,d,run(l,e,d)];r.push(x);}
return {probes:T.length,r};
};
if(JSON.stringify(audit())!=='{"probes":36,"r":[[1,2,7,[false,1860]],[2,0,8,[false,115216]],[2,1,9,[false,23460]],[1,3,9,[false,555778]]]}')throw Error("global interval budgets");
```

Archive parallels: [toothpick partner clocks](https://github.com/eliottcassidy2000/math/blob/22ffa118bd9bea634c404c628512398608c294e9/research/gauss-toothpick-partner-clocks-four-vertex-hamilton-family.md) distinguish a recorded partner from a phase, [physical Petersen wiring](https://github.com/eliottcassidy2000/math/blob/22ffa118bd9bea634c404c628512398608c294e9/research/hardy_petersen_physical_hamilton_cycles_vs_singer_20261213.md) does not identify a named edge with a group operation, and [Moore hidden-owner reads](https://github.com/eliottcassidy2000/math/blob/22ffa118bd9bea634c404c628512398608c294e9/research/moore57-latin-hidden-owner-pairs-sharp-mixed-reads.md) likewise compare coarse and fine observers on the same physical witness bank.

Additional seven-cut upper replay (two lies plus one erasure, or one lie plus three erasures):

```js
const upper = ()=>{
const V={O:[0,0],A:[0,-1],B:[0,-1,-1,-1],E:[0,-1,-1,0],F:[0,-1,0,0],C:[0,0,0,1,1,1,1,1],D:[0,1,1,1,1,0,1,1]},ids={O:0,A:0,B:1,E:1,F:1,C:2,D:2};
const names=Object.keys(V),Q=[];for(let i=0;i<names.length;i++)for(let j=i+1;j<names.length;j++)Q.push(names[i]+names[j]);let R=new Set([0]);
for(let a=0;a<2;a++)for(let b=0;b<4;b++)for(let c=0;c<8;c++)if(a===1||b===1||((b===0||b===2)&&c>=2)){
 let z=0,s=[a,b,c];Q.forEach(([x,y],i)=>{if(V[x][s[ids[x]]]!==V[y][s[ids[y]]])z|=1<<i;});if(!z)throw Error("bad zero");R.add(z);
}
R=[...R];if(R.length>=31)throw Error(R.length);const ALL=(1<<R.length)-1;const U=Q.map((q,i)=>R.reduce((s,x,j)=>s|((x>>i&1)<<j),0));const MAX=(1<<U.length)-1;
const pop=i=>{let c=0;while(i){i&=i-1;c++;}return c;};
function calc(L,E){for(let d=0;d<=12;d++){const seen=new Map();function ok(s,a,b,u,e,t){let r=s|a|b;if(!(r&1)||!(r&~1))return true;if(!t)return false;
 const c=s&1?0:a&1?1:2;for(let v=r&~1;v;v&=v-1){const bit=v&-v,k=31-Math.clz32(bit),c2=s&bit?0:a&bit?1:2, need=2*L-c-c2+e+1;if(t<need||pop(R[k]&u)<need)return false;}
 const key=[s,a,b,u,e,t].join();if(seen.has(key))return seen.get(key);let yes=false;
 for(let v=u;v;v&=v-1){const bit=v&-v,i=31-Math.clz32(bit),m=U[i],w=u^bit;if(!(r&m)||!(r&~m))continue;let good=true;for(const x of [m,ALL^m])if(!ok(s&x,(a&x)|(L?s&(ALL^x):0),(b&x)|(L>=2?a&(ALL^x):0),w,e,t-1)){good=false;break;}if(good&&(!e||ok(s,a,b,w,e-1,t-1))){yes=true;break;}}
 seen.set(key,yes);return yes;}
 if(ok(ALL,0,0,MAX,E,d))return d;
 }return null;}
const a=[];for(const [l,e] of [[2,1],[1,3]]){const x=[[l,e],calc(l,e)];a.push(x);}return {states:R.length,min:Math.min(...R.slice(1).map(pop)),a};
};
if(upper().a.some(([,d])=>d!==10))throw Error('upper');
```
