# Exact block shields for forward Rule 30: reduce the fair suffix-retreat bound to 0.415933

Littlewood's two-state shield reduces the leftward retreat of the deterministically protected prefix to 13/28 ≈ 0.464286 per step on a fair input. This extends it to exact fixed-size block tests, keeping just the overlap already inspected. The 4-step test gives exact speed 1753/4000 = 0.43825; the 8-step test has speed between 0.4159325 and 0.4159328, and in particular below 0.415933. This is an upper bound on the propagation of arbitrary changes to an unread right suffix through a typical fair prefix. It is not an estimate of the actual optimal damage speed, and not a single-seed center-column claim.

## The finite transfer is exact

Use rule A_(s+1)(i)=A_s(i−1) XOR (A_s(i) OR A_s(i+1)). Start a block of length w with a known prefix through b−1. Every position below b−w is automatically protected after w steps. For the next w positions (b−w through b−1), scan all values of the w unknown old cells through b+w−1. The common length of the initial output prefix among these w positions is c∈[0,w]. This is computed using exactly the last 2w known cells and those w hypothetical cells, by their light cones. The new certified boundary is b'=b−w+c, and the reward (retreat) is w−c. We deliberately do not advance the boundary to the right of b.

For a fixed full input, the boundary rule is monotone in b: knowing a larger prefix cannot lose a previously protected position, and the cap by b preserves this. Thus it defines a valid online reader: test success from a given prefix using arbitrary completion, and read one extra initial coordinate at a time when needed. Each adapted block's suffix computation is local to the currently certified cells, so the algorithm never has to query a hypothetical bit.

For the Markov law, observe the full 2w suffix at each block. Each observed cell has a distinct pivot, its leftmost initial ancestor, on which it is permutative. The history can restrict only original input coordinates at or to the right of the smallest such pivot. At the next block the old inspected pivots overlap the new suffix in precisely c positions, since elapsed time plus retreat shifts the rightmost pivot left by 2w−c. Those c positions are exactly the common output values from b−w through b'−1, already computed by the block rule. All remaining 2w−c suffix coordinates have strictly fresh pivots. Conditional on the entire earlier history and on later original coordinates, solve from larger to smaller of those pivots to see that the fresh cells are independent fair bits. In particular, it suffices to record the known length c and the c output bits. This gives at most 2^(w+1)−1 states, and the table is exact, not a Markov approximation.

For output width n sufficiently large compared to horizon T (e.g. n≥2T+2w), start by reading n+T input bits through coordinate n, then try farther cutoffs. Shifting the cut preserves the fair measure. If D_b is the retreat after the fixed sequence of blocks from b, the event that more than k additional reads are needed is precisely D_(n+1+k)>k. Consequently the stopping overhead has the same distribution as the actual retreat at a fixed cut. An incomplete terminal block can cost at most w−1 extra steps.

## Exact finite rational certificate

For a state s, let d(s) be its expected retreat for one block and let T be the transition matrix. If an integer potential H obeys

    L ≤ scale*d(s) + (T H)(s) − H(s) ≤ U

for every state, then after m blocks the expected retreat differs from its interval [mL/scale,mU/scale] by at most 2 max|H|/scale. Since the actual minus conditional rewards augmented by the potential are bounded martingale differences, the same per-block limiting bounds hold almost surely. Thus it is enough to find H numerically and check the displayed inequalities in *integers*; no numerical stationarity claim is needed.

The replay uses scale 10^6 and multiplies both sides by 2^(2w), an exact common denominator. At w=4 both bounds are exactly 448768000, giving speed 1753/4000. At w=8 the integer bounds are 218068449408 and 218068524352, giving the interval above. This yields a zero-error prefix reader with expected at most n+1.415933 T+O(1) queries on fair input, and the corresponding almost-sure protected-front bound. The same replay at w=9 (100 iterations already suffice for the integer potential) gives 1,023 states and integer bounds 970590272512 and 970590542848 with denominator 262144 times 10^6, per nine steps. The resulting sharper speed interval is (0.41138978,0.41138990), with expected read factor at most 1.411390.

```js
function block(t){
 const W=1<<(2*t),L=1<<t,out=new Uint16Array(W),pref=new Uint16Array(W),len=new Uint8Array(W);
 const evo=x=>{for(let i=0;i<t;i++)x^=x>>>1|x>>>2;return x&(L-1);};
 for(let x=0;x<W;x++){
  let base=evo(x),u=0;for(let y=1;y<L;y++){u|=base^evo(x+y*W);if(u&1)break;}
  let l=u?31-Math.clz32(u&-u):t;
  out[x]=t-l;pref[x]=base&((1<<l)-1);len[x]=l;
 }
 const table=[],Pr=Array.from({length:2*L-1},()=>0);Pr[0]=1;
 for(let l=0;l<=t;l++)for(let a=0;a<(1<<l);a++){
  const row=new Map(),z=1<<(2*t-l);let d=0;
  for(let f=0;f<z;f++){let x=f+(a<<(2*t-l)),j=((1<<len[x])-1)+pref[x]; row.set(j,(row.get(j)??0)+1/z);d+=out[x]/z;}
  table.push({row,d});
 }
 let cur=Pr,rate;for(let i=0;i<350;i++){
  let next=Array(Pr.length).fill(0);rate=0;
  for(let s=0;s<table.length;s++)if(cur[s]){const{row,d}=table[s];rate+=cur[s]*d;for(const [i,p]of row)next[i]+=p*cur[s];}
  cur=next;
 }
 const ids=cur.map((x,i)=>x>1e-14?i:-1).filter(x=>x>=0);
 return {rate,speed:rate/t,ids,table,pref,len,out};
}
function certify(t){
 const {table,rate}=block(t),n=table.length;
 let bias=Array(n).fill(0);
 for(let i=0;i<400;i++){
  const z=table.map(({row,d})=>d+Array.from(row.entries()).reduce((s,[j,p])=>s+p*bias[j],0));
  bias=z.map(x=>x-z[0]);
 }
 const scale=1_000_000,H=bias.map(v=>Math.round(v*scale));
 const den=1<<(2*t),max={s:-1,num:-Infinity},min={s:-1,num:Infinity};
 for(let i=0;i<n;i++){
  let {row,d}=table[i],q=Math.round(d*den)*scale-H[i]*den;
  for(let [j,p]of row)q+=Math.round(p*den)*H[j];
  if(q>max.num)Object.assign(max,{s:i,num:q});if(q<min.num)Object.assign(min,{s:i,num:q});
 }
 function reach(reverse){let vis=new Set([0]),stack=[0];const adj=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)for(let [j,p]of table[i].row)if(p)adj[reverse?j:i].push(reverse?i:j);while(stack.length)for(let j of adj[stack.pop()])if(!vis.has(j)){vis.add(j);stack.push(j);}return vis.size;}
 return {H,den,rate,max,min,lower:min.num/(den*scale*t),upper:max.num/(den*scale*t),conn:[reach(false),reach(true)]};
}
const f=certify(4),g=certify(8);
if(f.min.num!==448768000||f.max.num!==448768000)throw Error("four steps");
if(g.min.num!==218068449408||g.max.num!==218068524352)throw Error("eight steps");
if(g.conn.join()!=="511,511")throw Error("reachability");
```

For the nine-step replay, change both iteration limits in the listing to 100, replace the final assertions by the following, and use a one-pass sum for each row if desired.
```js
const h=certify(9);
if(h.min.num!==970590272512||h.max.num!==970590542848||h.conn.join()!=="1023,1023")throw Error("nine steps");
```
