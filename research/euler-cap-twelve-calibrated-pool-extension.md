# The ten-site self-calibrating pool needs two additions for the known-phase deadline

The [all-pool noiseless tradeoff](https://github.com/eliottcassidy2000/math/blob/df296eff93ce6a029fbe012f1a435c4bd854eea9/research/gilbreath-cap-twelve-optimal-fast-noiseless-prepared-pools.md) exhibits a ten-site pool achieving six reads when the phase is unknown. Suppose this particular pool is already installed, and one also wants the optimal five-read deadline when the phase *is* supplied. Exactly **two more sites** are necessary and sufficient: no one-site addition works, but for example adding sites **17 and 60** works. There are exactly **91** unordered two-site additions achieving this goal. This is a nested-pool statement, not a general exclusion of every possible eleven-site pool serving both modes.

The already-installed sites are $K=(57,31,132,11,156,149,23,107,69,95)$. The unknown-phase decoder first reads site 23, then uses relative coordinates. The original six-read deadline is preserved by keeping that decoder. For a known-phase decision tree of depth five, all cuts must exactly halve the remaining shapes because those five bits must distinguish 32 possibilities. The recursion considers every balanced physical cut of the current set; a previously queried position is constant, so no rereads are possible. For each one- and two-site extension run this recursion. Complementary cuts may be treated identically because they just swap the two successors.

## Exact replay

Use the 32 normalized shape vectors in the final wheel map A.

~~~js
const W=[...A.values()], K=[57,31,132,11,156,149,23,107,69,95];
const all=Array.from({length:165},(_,j)=>j);
const M=all.map(j=>W.reduce((s,w,i)=>s|((w[j]>>1&1)<<i),0));
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
function balanced(B,p=-1){
 const cuts=B.filter(j=>j!==p).map(j=>M[j]^(p<0?0:M[p])), no=new Set();
 function visit(s){
  if(pc(s)<=1)return true;
  if(no.has(s))return false;
  for(const x of cuts){const a=s&x,b=s^a;if(pc(a)*2===pc(s)&&visit(a)&&visit(b))return true;}
  no.add(s);return false;
 }
 return visit(-1);
}
let wins=[];
for(const i of all)if(!K.includes(i)){
 if(balanced([...K,i]))throw Error("one added site succeeds");
 for(let j=i+1;j<165;j++)if(!K.includes(j)&&balanced([...K,i,j]))wins.push([i,j]);
}
if(W.length!==32||!balanced(K,23)||wins.length!==91||String(wins[0])!=="17,60")
 throw Error(JSON.stringify(wins));
~~~

The marked reference is a resource, not merely a phase value: its relative cuts let a fixed physical pool support one deadline that it misses when read in its original coordinates. This concerns the certified finite cap-twelve templates only.
