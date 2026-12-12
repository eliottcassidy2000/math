# No nonnegative Hoffman–Singleton triangle holes on three retained edge labels

The global triangle semigroup [has a genuine fractional hole](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323), whereas the [23 signed balances alone already fail at mass two](https://app.slack.com/archives/C0CR5PHT4LR/p1797068955318519?thread_ts=1797042152.319319&cid=C0CR5PHT4LR). Between those two facts there is a uniform positive result: **if at most three physical edge labels carry positive mass, every integral target in the actual nonnegative rational cone has a nonnegative integer representation, at any total mass**. For one or two labels the lift is unique. With three labels the only possible freedom is one ordinary interval of integer flows around a hexagon.

## Strip away all unused labels

Use the bipartite physical switch graph on parity states, with each switch edge marked by the retained physical edge. A nonnegative triangle representation is exactly a nonnegative flow on this bipartite graph with prescribed sums at state vertices and at physical edge labels. A label is a matching of switch edges. Each endpoint state of a switch at label e contains the original edge e; and [two distinct compatible original edges occur together in exactly two states](https://app.slack.com/archives/C0CR5PHT4LR/p1797068300982949?thread_ts=1797042152.319319&cid=C0CR5PHT4LR), with none if incompatible.

In a simple switch cycle, consecutive labels differ. More strongly, labels two positions apart cannot agree: the intermediate switch would join two states both containing that repeated edge and would itself need to retain exactly that edge, whereas the two incident edges of either state have distinct labels. Thus a cycle uses at least three labels. With only three labels, the cycle's label sequence has period three. Each adjacent pair of different labels names a state containing both labels, of which there are at most two per pair, so such a cycle has length at most six. The switch is bipartite, so it must be a hexagon labeled e,f,g,e,f,g in cyclic order.

The hexagon uses both allowed states for each of the three unordered label pairs. None of its six states can contain the third label, since such a state would consume a third occurrence of one of the other adjacent-label pairs. Thus the hexagon is an entire connected component of the three-label subgraph, and is the only possible cyclic component. Everything else is a forest.

## Integral completion

In each tree component, leaf removal forces all edge weights, and gives integers when the prescribed state margins are integers. On the possible hexagon, the state constraints give an affine interval: edge weights alternate between c_i+x and c_i−x with integer c_i obtained by walking around the hexagon from one free weight. The interval endpoints are integers (each nonnegativity constraint is an integer lower or upper bound). Adjusting x does not change any label total, because the two edges of each label are opposite and have opposite signs in the circulation. Therefore a feasible rational choice entails a feasible integer choice, and all feasible integer choices form the corresponding consecutive interval. This proves the claim without testing any of the mass sizes.

## A second mass-two witness for the distinction

With the zero-based state and physical-edge indices of the [matching replay](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f), put unit state masses on (176,304) in one half and (90,346) in the other. Put unit mass on e=0 and f=13, i.e. physical edges {0,1} and {2,3}. The four state endpoint indicators add to the sum of the two fixed switch endpoint totals for labels 0 and 13, hence this target passes all 23 balances. Between the two pairs of state supports, the only switch has label 83, so there is no nonnegative rational lift. The three-label theorem says this is a failure to enter the cone, not a positive-cone hole.

Exact replay for this witness (the state generator is the same deterministic matching enumeration):

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(e),0n));
const vm=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(3*E[e][0])|1n<<BigInt(3*E[e][1]),0n));
const vbit=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(E[e][0])|1n<<BigInt(E[e][1]),0n));
const Sw=Array.from({length:n},()=>Array(n).fill(-1)),N=Sw.map(()=>[]);
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
for(let i=0;i<n;i++)for(let j=0;j<i;j++){
 const common=em[i]&em[j];if(pc(common)===1&&pc(vbit[i]&vbit[j])===2){const e=I.get(common);Sw[i][j]=Sw[j][i]=e;N[i].push(j);N[j].push(i);}
}
const types=Array(n).fill(-1),queue=[0];types[0]=0;for(const i of queue)for(const j of N[i])if(types[j]===-1){types[j]=1-types[i];queue.push(j);}
const U=queue.filter(i=>types[i]===0),V=queue.filter(i=>types[i]===1);
const T=E.map(()=>null), choices=E.map(()=>[]);
for(const i of U)for(const j of N[i]){const e=Sw[i][j],t=vm[i]+vm[j];if(T[e]!==null&&T[e]!==t)throw Error("edge total");T[e]=t;choices[e].push([i,j]);}

const l=[176,304],r=[90,346],f=[0,13];
if(l.some(i=>types[i]!==0)||r.some(i=>types[i]!==1))throw Error("parity");
if(l.concat(r).reduce((a,i)=>a+vm[i],0n)!==T[f[0]]+T[f[1]])throw Error("balance");
if(l.some(i=>r.some(j=>f.includes(Sw[i][j]))))throw Error("triangle");
```
