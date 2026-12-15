# The guard's dangerous hot pair has a unique universal one-site repair

Use exactly the [expanded one-step hot-drop envelope](https://github.com/eliottcassidy2000/math/blob/b34fea810cf81574407f7d024a25be722c4969f7/research/weil_gilbreath_248_guard_joint_hot_drop_exact_two_marks.md) for the stepped 248-gap guard. Pin +98 at its actual height 4, and suppose both critical marks +16,+17 have already fallen, from (6,8) to (2,4). All remaining cold toggles and one-step hot drops are still allowed. A change here is a synthetic height input, not a proposed way to edit prime gaps.

* **If no further hot mark drops, every cold completion fails.** So the critical pair is genuinely sufficient on that restricted fiber, not just a witness at the actual cold bits.
* **Pinning +11 to its lowered value 52 restores the whole guard for every remaining completion.** Its actual value is 56, ending at 191,913,203. This is the only single additional pin, to either allowed value at any free site, that guarantees safety of the bad-pair fiber.
* **Exactly 3,667,120 of 16,777,216 equally weighted assignments to the 24 relevant remaining switches fail.** The fraction is 229,195/1,048,576. Other free switches multiply both counts equally. This is uniform counting on the synthetic fiber, not a probability estimate on prime inputs.

The distinction between a point repair and a universal repair matters. With all other free marks actual, lowering any of +0,+9,+10,+11 suffices. Only +11 works without supplying the other marks. Across all free switches the inclusion-minimal sets of further flips giving at least one safe completion are
```
{0}, {9}, {10}, {11}, {3,5}, {24,27,28}, {23,27,28},
{22,25,27,28}, {21,25,27,28}, {19,20,21,22,23,24}.
```
These are minimal *point* repairs, not all universal pins, because the fold is not monotone in the drops.

## Proof and replay

In the shared-input decision diagram, take the cofactor (drop16, drop17, flip98)=(1,1,0), reduce repeated and equal branches, and count the bad leaves with a factor of two for each skipped free switch. The conditioned diagram has 41 nonterminal nodes and 24 variables. For each relevant address, restrict separately to its two possible values; all irrelevant addresses leave the diagram unchanged. Exactly one restriction gives a constant zero diagram. Restricting every other hot variable to its no-drop branch gives constant one. The minimal repair sets use the same branch-antichain recurrence as the failure census, with the terminal roles interchanged.

```js
const z=(function(){
const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-70,hi=120;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),max=Math.max(...raw),U=Array(max+1).fill(Infinity),L=[],R=[],unique=new Map, memo=new Map(),bool=new Map();
function mk(i,l,r){if(l===r)return l;const k=i+','+l+','+r;let a=unique.get(k);if(a!==undefined)return a;const x=U.length;if(x>1200000)throw Error('size limit');U.push(i);L[x]=l;R[x]=r;unique.set(k,x);return x;}
function op(a,b,mode){if(a>b)[a,b]=[b,a];if(a===b)return mode?a:0;if(b<=max)return mode?a|b:Math.abs(b-a);const m=mode?bool:memo,k=a+','+b;let q=m.get(k);if(q!==undefined)return q;const u=Math.min(U[a],U[b]);q=mk(u,op(U[a]===u?L[a]:a,U[b]===u?L[b]:b,mode),op(U[a]===u?R[a]:a,U[b]===u?R[b]:b,mode));m.set(k,q);return q;}
const mt=new Map();
function hot(a){if(a<=max)return +(a>4);if(mt.has(a))return mt.get(a);const q=mk(U[a],hot(L[a]),hot(R[a]));mt.set(a,q);return q;}
const cells=[];let row=raw.map((x,i)=>([0,4].includes(x)?mk(lo+i,x,4-x):x>4?mk(lo+i,x,x-4):x)), F=0,trace=[];
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
for(let d=0;d<=63;d++){
 for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
   cells.push([j,d]);const q=hot(row[j-lo]);if(q){F=op(F,q,true);trace.push([j,d,q]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],false);
}
const vars=new Set,seen=new Set();function visit(a){if(a<=max||seen.has(a))return;seen.add(a);vars.add(U[a]);visit(L[a]);visit(R[a]);}visit(F);
const V=[...vars].sort((a,b)=>a-b);
function assignment(bits){let a=F;while(a>max){const i=V.indexOf(U[a]);a=(bits>>BigInt(i)&1n)?R[a]:L[a];}return a;}
const singles=V.filter((_,i)=>assignment(1n<<BigInt(i)));
const witness=[];
if(V.length<=22){for(let i=1;i<2**V.length;i++){if(witness.some(x=>(x&i)===x))continue;if(assignment(BigInt(i)))witness.push(i);}}

const keys=new Map();
function minsets(a){if(a<=max)return a?[0n]:[];if(keys.has(a))return keys.get(a);const i=1n<<BigInt(V.indexOf(U[a]));const all=[...minsets(L[a]),...minsets(R[a]).map(x=>x|i)];let S=[];for(let x of all){if(S.some(y=>(y&x)===y))continue;S=S.filter(y=>(y&x)!==x);S.push(x);}keys.set(a,S);return S;}
const S=minsets(F), positions=m=>V.filter((x,i)=>((m>>BigInt(i))&1n)!==0n);
let best=100,sol=new Set,depth=0;
function go(H){let p=positions(H), l=p.length;if(l>best)return;const B=S.filter(x=>!(x&H));if(!B.length){if(l<best){sol.clear();best=l;}sol.add(p.join());return;}
 if(l===best)return;
 const q=B.reduce((a,b)=>positions(a).length<=positions(b).length?a:b);for(let j=0;j<V.length;j++)if((q>>BigInt(j))&1n)go(H|(1n<<BigInt(j)));
}go(0n);

function evaluate(states){let a=F;while(a>max)a=states.get(U[a])?R[a]:L[a];return a;}
const forced=new Map([[16,1],[17,1],[98,0]]);const W=V.filter(x=>!forced.has(x));
function reduce(a){if(a<=max)return a;if(forced.has(U[a]))return reduce(forced.get(U[a])?R[a]:L[a]);return mk(U[a],reduce(L[a]),reduce(R[a]));}
const Z=reduce(F);const act=new Set(),met=new Set();function walk(a){if(a<=max||met.has(a))return;met.add(a);act.add(U[a]);walk(L[a]);walk(R[a]);}walk(Z);
const T=[...act].sort((a,b)=>a-b),get=new Map();function ant(a){if(a<=max)return a?[]:[0n];if(get.has(a))return get.get(a);let x=1n<<BigInt(T.indexOf(U[a]));let all=ant(L[a]).concat(ant(R[a]).map(y=>y|x)),out=[];for(const y of all){if(out.some(s=>(s&y)===s))continue;out=out.filter(s=>(s&y)!==y);out.push(y);}get.set(a,out);return out;}
const rep=ant(Z).map(y=>T.filter((_,i)=>y>>BigInt(i)&1n));
let hist=new Map();const used=[];for(const q of T){const f=q=>raw[q-lo]>4;used.push([q,f(q),evaluate(new Map([...forced,[q,1]]))]);}
function prob(a,p,q,m){if(a<=max)return a;if(m.has(a))return m.get(a);const x=raw[U[a]-lo]>4?p:q,y=(1-x)*prob(L[a],p,q,m)+x*prob(R[a],p,q,m);m.set(a,y);return y;}

function co(a,x,b){if(a<=max||U[a]>x)return a;if(U[a]===x)return b?R[a]:L[a];return mk(U[a],co(L[a],x,b),co(R[a],x,b));}
const id=(a,i)=>{ if(a<=max)return a?1n<<BigInt(T.length-i):0n;const j=T.indexOf(U[a]);return ((id(L[a],j+1)+id(R[a],j+1))<<BigInt(j-i));};
let m1=[];for(const t of T)for(const b of [0,1])if(co(Z,t,b)===0)m1.push([t,b]);
const bad=id(Z,0);
const H=T.filter(t=>raw[t-lo]>4);const C=H.reduce((a,t)=>co(a,t,0),Z);return {noOtherHot:C,heights:[0,9,10,11,16,17].map(t=>[t,raw[t-lo],P[K+t]]),bad:String(bad),total:String(1n<<BigInt(T.length)),m1,used,live:met.size,rep,half:prob(Z,0.5,0.5,new Map()),coldOnly:prob(Z,0,0.5,new Map()),hotOnly:prob(Z,0.5,0,new Map())};
})();
if(z.bad!=='3667120'||z.total!=='16777216'||z.noOtherHot!==1||JSON.stringify(z.m1)!=='[[11,1]]')throw Error(JSON.stringify(z));
console.log(z);
```
