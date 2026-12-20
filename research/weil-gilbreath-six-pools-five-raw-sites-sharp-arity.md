# Six fresh pools on five raw Pascal sites: sharp fan-in four

The finite twelve-coordinate four-toggle plateau has 299 weight-at-most-three alternatives. On the [five raw sites of its unique minimum coordinate witness](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), namely 1,2,3,4,12, six distinct adaptive binary pools tolerate one silent lie. The least maximum raw fan-in **on those five sites and within six attempts** is **four**. A tree below spends at most **14 raw incidences** on any branch (upper bound, not an optimality statement for incidence). This differs from [the seven fixed reads and 15-incidence optimum](https://github.com/eliottcassidy2000/math/blob/1b823cb72c074b02bb54f72ca645ebd487597eeb/research/erdos-gilbreath-hamming-bank-minimum-raw-incidence.md) and from the interval-only or unrestricted-coordinate fan-in problems.

## Exact state and exhaustive lower bound

Use ordinary bit masks, with raw coordinate j represented by 2^(j−1). The Pascal matrix P sends toggles to raw inputs and is its own inverse, but a **query** pulls back by P transpose. This distinction matters because P is triangular, not symmetric. Deduplicate the bad inputs by their difference from the true word on the five raw sites. Keep Z, O as the subsets of bad differences consistent with zero or one lies used and g as the reference's remaining allowance (2 means one lie remains, 1 means none). For query q, partition the differences by the truthful answer after centering, with masks F and T. Report zero updates (Z,O,g) to (Z&F,(O&F)|(Z&T),g); report one updates it to (Z&T,(O&T)|(Z&F),g shifted right). A sound tree must win on both. Remove the probe from that branch even if the report is wrong. Reject if g=0, accept if no bad state remains, and otherwise a zero remaining budget loses. Exhaustively trying every unused pool is complete by this recurrence.

Cap three gives no six-attempt tree (1,446,120 recursive visits in this implementation); cap four yields the displayed tree, checked independently at every lie position on all 300 physical inputs, not only on the projected states. A raw mask costs its popcount. Terminal -1 means reject, -2 means accept; zero means no feasible strategy, not a terminal. The two child indices are the answers relative to the reference.

```js
function solve(cap) {
const n=12, W=x=>{let k=0;while(x){x&=x-1;k++}return k},A=2062;
const raw=x=>{let y=0;for(let i=0;i<n;i++)for(let j=i;j<n;j++)if((i&j)===i&&(x>>j&1))y^=1<<i;return y};
const bad=Array.from({length:1<<n},(_,i)=>i).filter(x=>W(x)<=3);
const dict=Array.from({length:4095},(_,i)=>i+1).filter(x=>!(x&~2063)&&W(x)<=cap);const data=[...new Set(bad.map(x=>[1,2,4,8,2048].reduce((v,q)=>v|(W(raw(q)&(x^A))%2?q:0),0)))];const Q=dict.map(q=>data.reduce((s,x,i)=>s|(W(q&x)%2?1<<i:0),0)), U=(1<<data.length)-1;
let nodes=0;const memo=new Set();function win(Z,O,g,k,used){nodes++;if(!g)return -1;if(!(Z|O))return -2;if(!k)return 0;
const key=[Z,O,g,k,used].join(",");if(memo.has(key))return 0;
for(let i=0;i<Q.length;i++)if(!(used>>i&1)){
 const q=Q[i],u=used|1<<i;
 const l=win(Z&~q,(O&~q)|(Z&q),g,k-1,u);if(l===0)continue;
 const r=win(Z&q,(O&q)|(Z&~q),g>>1,k-1,u);if(r!==0)return [dict[i],l,r];
}
memo.add(key);return 0}return {tree:win(U,0,2,6,0),nodes};
}
const a=solve(3),b=solve(4);
if(a.tree||!b.tree||a.nodes!==1446120) throw Error("search");
function verify52() {
const n=12, W=x=>{let k=0;while(x){x&=x-1;k++}return k},A=2062;
const raw=x=>{let y=0;for(let i=0;i<n;i++)for(let j=i;j<n;j++)if((i&j)===i&&(x>>j&1))y^=1<<i;return y};
const bad=Array.from({length:1<<n},(_,i)=>i).filter(x=>W(x)<=3);
const tree=[3,[5,[15,[2048,[2056,-2,[2057,-2,-1]],[2049,[2056,-2,-1],-1]],[8,[2048,[2062,-2,-1],-1],-1]],[4,[8,[2051,[2060,-2,-1],-1],-1],-1]],[2,[5,[8,[2050,[2061,-2,-1],-1],-1],-1],-1]];let runs=0,peak=0;for(const x of [A,...bad])for(let lie=0;lie<=6;lie++){let u=tree,k=0,used=0, masks=new Set;while(Array.isArray(u)){let [m,L,R]=u;
if(m&~2063||masks.has(m)||W(m)>4)throw Error("not fresh");masks.add(m);used+=W(m);
let flip=(W(raw(m)&(x^A))&1)^Number(++k===lie);u=flip?R:L;
}if(u!==(x===A?-2:-1)||k>6)throw Error([x,lie]);runs++;peak=Math.max(peak,used);}return {runs,peak};
}
const v=verify52();
if(v.runs!==2100||v.peak!==14) throw Error("replay");
```

The lower bound does not exclude six triples if more raw locations are permitted. The finite proof checks a local parity clock, not the raw prime gaps on the longer tape or the infinite conjecture.
