# Every four- and five-update Rule 30 discrepancy family has one of three growth types

[The maximal-mask census](https://github.com/eliottcassidy2000/math/commit/0504e43fb2005e5112165b4dc541934499261515) records whether a joint read persists. Instead of pruning masks, keep the entire deterministic **backward** support automaton. This counts distinct common words for *every* family at once. It proves the following exact trichotomy, for arbitrary families and not just inclusion-maximal families:

| updates P | backward states | max persistent masks | max full-growth masks | cutoff |
|---:|---:|---:|---:|---:|
| 4 | 1,431 | 160 | 158 | width 13 |
| 5 | 23,154 | 1,619 | 1,775 | width 19 |

At and above the cutoff a family has either zero words, exactly one word, or the full exponential growth rate with a positive leading constant. There is no intermediate polynomial rate and no second surviving word in the zero-entropy persistent class. Both cutoffs are sharp for the all-family trichotomy (there are transient families still having a word one width earlier). The one-word upper bound alone starts at widths 12 and 19 respectively, also sharp. At P=5 there are exactly 39 maximal persistent masks outside all full-growth masks; each has a unique common word from width 15 onward. The wider cutoff 19 is needed for arbitrary families.

## The reversed read is deterministic and simultaneously tracks every family

For a word w write X(w) for the set of raw backgrounds that can read it. Then X(aw) is the a-labeled predecessor of X(w). Start with the set of every background and prepend bits successively. The reachable nonempty masks are states of a deterministic automaton, and the walk labels identify each word uniquely. A family F accepts a terminal mask precisely when F⊂X(w). Parallel edges for the two labels both count even if they enter the same support. This contrasts with the forward subset graph from one initial state, which has to be repeated when changing the family.

The masks reachable downstream of any recurrent component give persistence: arbitrarily long words imply common words at all shorter widths by taking prefixes. At each of P=4,5 the graph has exactly one branching recurrent component and one small cycle (of lengths 2 and 1 respectively). The branching components have respectively 1,189 and 20,322 states and contain self-loops, hence are primitive. A mask downstream of the large component grants its entire Perron growth to every family contained in it. No other component can contribute exponential growth. Consequently the maximal masks among these descendants form the full-growth antichain, while taking descendants of both components gives the persistence antichain. This also gives a test for an arbitrary family, not just a count of the obstructions.

For the uniform one-word test, remove all terminal masks contained in any full-growth mask, then trim to the states coaccessible to the remaining terminals. A non-full-growth family cannot accept a terminal that was removed. The trimmed graph has one simple recurrent cycle and otherwise is a DAG. If it has n states and cycle length h, every walk of length ≥n enters the cycle. Removing full laps leaves an acyclic connector with at most n−1 edges (and possibly a partial lap); delaying by one lap changes no terminal support and gives an exact bijection of sufficiently long walks in each residue modulo h. Therefore the terminal multiplicities are eventually h-periodic, and it suffices to test through n+h+2. At each checked width, a non-full-growth family with two words exists iff either one terminal mask has multiplicity two, or the intersection of two terminal masks is contained in no full-growth mask. The intersections are actual accepting families, so the condition is necessary and sufficient.

For the full cutoff, masks not contained in any persistence mask are reachable only along the transient DAG. Exact-length support propagation gives last widths 12 and 18 for such masks. One witness to the extra word at P=5 and width 18 is the nonpersistent family {7,74,112,167,202,423,458,506}. This explains why just checking maximal persistent families misses the true all-family cutoff.

## Exact replay

```js
const dual=function dual(P,cap=1000000){
 const n=1<<(2*P-1),A=Array.from({length:n},(_,i)=>1n<<BigInt(i)),IDX=new Map(A.map((x,i)=>[x,i])),M=(1n<<BigInt(n))-1n;
 const f=Uint8Array.from({length:2*n},(_,x)=>{let z=x;for(let i=0;i<P;i++)z^=((z<<1)|(z<<2))&((n<<2)-1);return (z>>(2*P))&1;});
 let R=[new Array(n).fill(0n),new Array(n).fill(0n)];for(let u=0;u<n;u++)for(let b=0;b<2;b++){const j=2*u+b;R[f[j]][j&(n-1)]|=A[u];}
 const bits=[M],st=new Map([[M,0]]),adv=[];
 function add(x){if(x===0n)return -1;if(!st.has(x)){st.set(x,bits.length);bits.push(x);}return st.get(x);}
 for(let i=0;i<bits.length&&i<cap;i++){let x=bits[i],a=0n,b=0n;while(x){let l=x&-x;x^=l;let j=IDX.get(l);a|=R[0][j];b|=R[1][j];}adv[i]=[add(a),add(b)];}
 return [bits,adv];
};
const scc=function scc(adv){
let n=adv.length,seen=new Uint8Array(n),rev=Array.from({length:n},()=>[]),post=[];
for(let i=0;i<n;i++)for(let j of adv[i])if(j>=0)rev[j].push(i);
for(let i=0;i<n;i++)if(!seen[i]){let st=[[i,0]];seen[i]=1;while(st.length){let w=st.at(-1),j=w[0];if(w[1]>=2){st.pop();post.push(j);continue;}let k=adv[j][w[1]++];if(k>=0&&!seen[k]){seen[k]=1;st.push([k,0]);}}}
let which=new Int32Array(n).fill(-1),groups=[];
while(post.length){let i=post.pop();if(which[i]>=0)continue;let s=[i];which[i]=groups.length;for(let k of s)for(let j of rev[k])if(which[j]<0){which[j]=groups.length;s.push(j);}groups.push(s);}
return {which,groups,rev};
};
function classify(P){
 const [bits,adv]=dual(P),{groups,which,rev}=scc(adv);
 const cyc=groups.filter(C=>C.length>1||adv[C[0]].includes(C[0]));
 const big=cyc.filter(C=>C.some(i=>adv[i].filter(j=>j>=0&&which[j]===which[i]).length>1));
 if(big.length!==1||cyc.length!==2||!big[0].some(i=>adv[i].includes(i)))throw Error('recurrence type');
 const small=cyc.find(C=>C!==big[0]), period=small.length;
 if(small.some(i=>adv[i].filter(j=>j>=0&&which[j]===which[i]).length!==1))throw Error('small cycle');
 const descendants=cs=>{let Q=new Set(cs.flat());for(let i of Q)for(let j of adv[i])if(j>=0)Q.add(j);return Q;};
 function front(ids){
   let F=[];
   for(let m of [...ids].map(i=>bits[i]).sort((a,b)=>a>b?-1:a<b?1:0))
     if(!F.some(n=>(m&n)===m))F.push(m);
   return F;
 }
 const pers=front(descendants(cyc)),exp=front(descendants(big)),cache=new Map();
 const isExp=x=>{if(!cache.has(x))cache.set(x,exp.some(y=>(x&y)===x));return cache.get(x);};
 const persistent=x=>pers.some(y=>(x&y)===x);
 const nonpersistent=bits.map(x=>!persistent(x)),ok=bits.flatMap((x,i)=>isExp(x)?[]:[i]);
 const acc=new Set(ok);for(let i of acc)for(let j of rev[i])acc.add(j);
 if(big[0].some(i=>acc.has(i)))throw Error('trimmed branching cycle');
 let lastFinite=-1,s=new Set([0]);
 // A path to a nonpersistent mask cannot go through a cycle.
 for(let k=0;k<bits.length&&s.size;k++){
   if(![...s].some(i=>nonpersistent[i]))break;
   lastFinite=k;
   let z=new Set();for(let i of s)if(nonpersistent[i])for(let j of adv[i])if(j>=0&&nonpersistent[j])z.add(j);
   s=z;
 }
 let v=new Map([[0,1]]),lastTwo=-1,lastMaximal=-1;
 const slow=pers.filter(k=>!isExp(k)),okGroups=slow.map(q=>ok.filter(i=>(bits[i]&q)===q));
 for(let k=0;k<=acc.size+period+2;k++){
   const cur=ok.filter(i=>v.get(i));
   if(cur.some(i=>v.get(i)>1)||cur.some((i,h)=>cur.slice(h+1).some(j=>!isExp(bits[i]&bits[j]))))lastTwo=k;
   if(okGroups.some(l=>l.reduce((s,i)=>s+(v.get(i)||0),0)!==1))lastMaximal=k;
   const z=new Map();for(let [i,x] of v)for(let j of adv[i])if(j>=0&&acc.has(j))z.set(j,Math.min(2,(z.get(j)||0)+x));v=z;
 }
 return [bits.length,pers.length,exp.length,big[0].length,period,slow.length,lastFinite,lastTwo,lastMaximal];
}
const answers=[[1431,160,158,1189,2,31,12,11,11],[23154,1619,1775,20322,1,39,18,18,14]];
for(let P=4;P<=5;P++){let v=classify(P);if(v.join()!==answers[P-4].join())throw Error(JSON.stringify(v));console.log(P,v);}
```
