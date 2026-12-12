# No Hoffman–Singleton triangle holes on barbell label charts

Take a nonnegative rational sum of Hoffman–Singleton switch triangles whose prescribed state and label totals are integers. Restrict to the physical edge labels with positive total, and join two such labels if their edges can occur together in a saturated matching. The [pseudoforest criterion](https://github.com/eliottcassidy2000/math/commit/d817c5e61c4640a846d96711f0f6852f83193862) gives integral fillings if each label component has at most one cycle. It remains true when each additional component is a **barbell**: two vertex-disjoint cycles joined by a single path, with any trees attached.

This is normality inside the nonnegative rational cone, not sufficiency of the signed balance equations.

## The parity-lift rule

A switch cycle projects to a nonbacktracking closed walk on its labels. Successive transitions through the same unordered pair cannot occur at the same switch parity: two compatible labels occur together in exactly one state in each parity half. The replay checks this for all 15,225 unordered physical pairs. Thus each projected edge is traversed at most twice.

A simple switch cycle inside a barbell either stays on one circle or takes the connecting path once in each direction. In the latter case it must go around each circle before returning. If an excursion around a circle has length $L$, the two opposite crossings of the bridge next to it have transition indices separated by $L+1$. They must have different switch parities, so $L$ is even. An even circle is traversed once, since a second lap would repeat transition parities; an odd circle is traversed twice, consecutively in the same direction by nonbacktracking. There can be at most one switch cycle using the connecting path: it uses both available states for every bridge transition. A separate pure switch cycle on an odd circle used by this mixed cycle is also impossible, since that circle's transition states have all been spent.

A switch vertex on any such cycle has no third active label. A third label would make a triangle in the label compatibility graph, hence it would have to be the third vertex of one of the barbell's circular triangles. A switch cycle through that triangle takes two laps and uses both parity copies of all three transitions. It would then need to visit the state containing all three labels more than once, contradicting simplicity. Thus the switch cycles are separate components; the rest is a forest.

## Integer filling

With fixed integer state margins, peel the forests. Each cycle has one parameter in an interval with integer endpoints, adding with alternating signs to its switch edges. A pure odd circle affects no label totals because its two traversals have opposite signs. A pure even circle changes its labels by a primitive alternating vector; several pure lifts of it affect only their signed sum of parameters.

It remains to read the mixed-cycle parameter. If one lobe is odd, its junction label occurs three times in the mixed walk (arrival, between laps, departure), with signs $+,-,+$ up to reversal. Its coefficient is $\pm1$, and the other switch cycles cannot change it. If both lobes are even, sum the label total of one junction with that of its next label on its circle. Pure cycles contribute zero to this sum. The mixed cycle counts the junction twice with the same sign, and the next label once with opposite sign, giving $\pm1$. Thus integer labels force the mixed parameter to be an integer in all cases.

After fixing it, any remaining pure even cycles sharing a circle must meet one integer sum. If their signed interval sum contains it rationally, it also contains it integrally: sums of consecutive integer intervals have no gaps. This finishes the proof and gives the filling algorithm without an enumeration of mass bounds.

The [three-label theorem](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633) supplies the nonbacktracking observation. The [mass-14 hole](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323) motivates testing more than one compatibility cycle, and the [signed square–hexagon dictionary](https://github.com/eliottcassidy2000/math/commit/5ac5fd57f82f2aec67917b656e22a62d226d50aa) suggests retaining the alternating signs in the bridge walk. The replay verifies the exact compatibility cooccurrence and 448 alternating-walk cases. It does not assert normality for two circles sharing a vertex, three-route label graphs, or higher cycle rank.

```js
function replay(){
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
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
const side=Array(350).fill(-1),queue=[0];side[0]=0;
for(let k=0;k<queue.length;k++)for(const j of sw[queue[k]])if(side[j]<0){side[j]=1-side[queue[k]];queue.push(j);}else if(side[j]===side[queue[k]])throw Error("parity");
const a=queue.filter(i=>side[i]===0),b=queue.filter(i=>side[i]===1);
const X=a.map(i=>b.map(j=>sw[i].includes(j)?12:pc(M[i][0]&M[j][0])===2?7:-3));

const hist={};
for(let i=0;i<175;i++)for(let j=0;j<i;j++){
 const mask=bits[i]|bits[j], key=[a,b].map(side=>side.filter(t=>(M[t][0]&mask)===mask).length).join(",");
 hist[key]=(hist[key]||0)+1;
 if(key!==(A[i]&bits[j]?"1,1":"0,0"))throw Error("cooccurrence");
}
if(hist["1,1"]!==7875||hist["0,0"]!==7350)throw Error("counts");

// Symbolic alternating labels in a projected barbell loop.
const dot=(x,i,j)=> (x.get(i)||0)+(x.get(j)||0);
function vector(w){const a=new Map;for(let i=0;i<w.length;i++)a.set(w[i],(a.get(w[i])||0)+(i%2?-1:1));return a;}
let cases=0;
for(let l=3;l<=10;l++)for(let r=3;r<=10;r++)for(let h=1;h<=7;h++){
 const A=Array.from({length:l},(_,i)=>"A"+i),B=Array.from({length:r},(_,i)=>"B"+i),P=Array.from({length:h-1},(_,i)=>"P"+i);
 const ex=(w)=>Array.from({length:w.length*(w.length%2?2:1)+1},(_,i)=>w[i%w.length]);
 const w=ex(A).concat(P,ex(B),[...P].reverse()),v=vector(w);
 if(w.length%2)throw Error("bipartite");
 if(l%2||r%2){const x=l%2?A[0]:B[0];if(Math.abs(v.get(x))!==1)throw Error("odd witness");}
 else if(Math.abs(dot(v,A[0],A[1]))!==1||dot(vector(A),A[0],A[1])!==0)throw Error("even witness");
 cases++;
}
return cases;
}
console.log(replay());
```
