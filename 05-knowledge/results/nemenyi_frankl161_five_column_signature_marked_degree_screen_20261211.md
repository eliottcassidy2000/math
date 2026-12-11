# Frankl 161: 178 of 184 five-column graph/ground cases are excluded

The [six-column exclusion](https://github.com/eliottcassidy2000/math/commit/2c14655a8ecc58d260f075452cab0176fce57612) leaves at most five active exterior columns in the antichain, no-triple, seven-edge projection with exactly two degree-77 witnesses. Here the five-column graphs are screened across the current projected ground range \(14\le g\le21\). **Only six graph/ground cases remain in this relaxation**:

| graph | edge unions | projected ground sizes still passing |
|---|---:|---|
| \(P_3+K_2\) | 7 | 14, 15, 16, 17 |
| \(K_3+K_2\) | 9 | 14, 15 |

The 178 exclusions are conditional branch cuts. A survivor is not a candidate set family and this does not change the proposed universal 161 lower bound.

## 1. Local table, including empty signatures

Use the [seven-column signature knapsack](https://github.com/eliottcassidy2000/math/blob/901da99f8c680f7900fc15b0fcdfeaeb83722a50/05-knowledge/results/nemenyi_frankl161_seven_column_signature_dp_exclusion_20261211.md). The graph census covers each graph by a spanning star forest, enumerates edge additions under the edge-union ceiling, then canonizes by permutation of the five active vertices. It finds 23 graphs. Their row caps use the forced three-layer table, the antichain shell, and the cheap/expensive charge for extra exterior masks \(X\) common to both singleton witness fibers.

On a given inactive trace, each independent witness-free row \(A\) forces all its nonbaseline joins \(A\cup e\) with nonempty edge unions \(e\). At five active columns this signature **can be empty**. Count all admissible empty-signature rows in the relaxation rather than prescribing that they occur or silently discarding them. Every nonempty signature spends at least one slot, so at most \(s\) copies of one inactive-trace size need nontrivial assignments in the knapsack, where \(s=78-g-2L\) is the spare witness budget and \(L\) is the number of nonempty edge unions. The empty-signature rows are counted for *all* copies of the trace size.

For chosen cheap-mask count \(c\) and independent witness-free row upper bound \(B\), the row ceiling is
\[
 N=159-g-|E|+c+B.
\]
Its slack \(\delta=N-154\) bounds the total omissions from the potential witness-free categories. Just the coarse row and one-vertex bounds leave 47 cases.

## 2. Retain which forced masks hit one active column

Fix the active column \(v\) maximizing \(4l_v-d_v\), where \(l_v\) is its incidence among edge unions and \(d_v\) its graph degree. For a set of selected signatures, record \(z_v\), the number of **distinct expensive required masks containing \(v\)**. Also record \(B_v\), the number of independent witness-free rows containing \(v\). The four rows at each such expensive exterior (two singleton witnesses, both witnesses, and the potential witness-free row) give \(4z_v\) incidences subject only to the same omission slack for the last component. The independent rows contribute \(B_v\), not just an anonymous row count. Thus
\[
 \deg(v)\ \ge\ 4l_v-d_v+2g+2c+|E|-7+4z_v-(B-B_v).
\]
Indeed the coarse lower bound before subtracting slack is \(4l_v-d_v+g+3c-2\); add \(4z_v+B_v\) and subtract \(\delta\). The same total slack pays for omitted ordinary, cheap, and expensive witness-free rows, so it is subtracted only once.

For a prescribed union of signatures, allowing all independent rows supported by that union only enlarges the row cap and weakens this degree test: each extra row either leaves \(B-B_v\) unchanged or increases it. Thus the per-trace estimator can keep every such row without assuming they are jointly realizable. Combine states by cheap and expensive required-mask counts and the additive statistic \(4z_v-(B-B_v)\). The knapsack keeps the largest \(B\) at a common state; within identical mask budgets, a state with lower statistic and larger \(B\) safely dominates. Extra expensive masks need not be tracked at \(v\) (omitting their incidence weakens the test), and the actual cheap count \(c\) is allowed to exceed the number required by the signatures.

This marked charge reduces the 47 coarse survivors to the six in the table. The remaining cases still need sharper feedback, for example simultaneous loads at two or more columns, or compatible-union closure across distinct inactive traces.

## Standalone exact certificate (Node.js)

The last line reports 184 inputs, 178 exclusions, 47 refined cases, and the six relaxation survivors. In each survivor tuple the final two values are the separate relaxed row cap and degree floor; they are not claimed to be jointly attained.

~~~js
function pareto(M){
 const G=new Map();
 for(const [k,b] of M){const a=k&4095;(G.get(a)??G.set(a,[]).get(a)).push([k,b]);}
 const P=new Map();
 for(const L of G.values()){
  let h=-1;L.sort((a,b)=>a[0]-b[0]);
  for(const [k,b] of L)if(b>h){P.set(k,b);h=b;}
 }
 return P;
}function forests(n){
 const out=[];
 function go(left,min,L){
  if(!left){const E=[];let i=0;for(const q of L){for(let j=1;j<q;j++)E.push((1<<i)|(1<<(i+j)));i+=q;}if(E.length<=5)out.push(E);return;}
  for(let q=min;q<=left;q++)go(left-q,q,[...L,q]);
 }
 go(n,2,[]);return out;
}
function list(n,cap,fn){
 let cnt=0,max=0;
 for(const E of forests(n)){
  const J=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!E.includes((1<<i)|(1<<j)))J.push((1<<i)|(1<<j));
  const expand=(L,e)=>{const U=new Set(L);for(const a of L)U.add(a|e);return [...U];};
  let L=[0];for(const e of E)L=expand(L,e);
  const scan=(i,L,A)=>{
   if(L.length>cap+1)return;cnt++;max=Math.max(max,E.length+A.length);
   if(fn)fn([...E,...A],L);
   for(let j=i;j<J.length;j++)scan(j+1,expand(L,J[j]),[...A,J[j]]);
  };
  scan(0,L,[]);
 }
 return [n,cnt,max];
}

function best(g,E,track=false){
 const k0=32-Math.clz32(E.reduce((a,b)=>a|b,0)),R=g-2-k0,all=(1<<k0)-1;
 const L=new Set([0]);for(const e of E)for(const a of [...L])L.add(a|e);L.delete(0);
 const s=78-g-2*L.size;
 if(s<0)return [-1,Infinity];
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
 const bp=x=>{let k=0;for(;x;x&=x-1n)k++;return k};
 const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x};
 let D=new Map([[80*64*64,0]]),optCount=0,free=0,freeMiss=0;
 const vals=Array.from({length:k0},(_,i)=>4*[...L].filter(m=>m>>i&1).length-E.filter(m=>m>>i&1).length),v=vals.indexOf(Math.max(...vals)),V=1<<v;
 for(let r=0;r<=R;r++){
  let cheap=0n,has=0n;for(let j=0;j<=all;j++)if(j&V)has|=1n<<BigInt(j);for(let j=0;j<=all;j++)if(pop(j)+r===g-3)cheap|=1n<<BigInt(j);
  const counts=m=>[bp(m&cheap),bp(m&~cheap)],cost=m=>{const [c,z]=counts(m);return c+2*z};
  const signatures=[];
  for(let a=0;a<=all;a++)if(pop(a)+r>=3&&!E.some(e=>(a&e)===e)){
   let t=0n;for(const e of L){const y=a|e;if(!(r===0&&L.has(y))&&!(r===R&&y===all))t|=1n<<BigInt(y);}
   if(!t){free+=choose(R,r);if(!(a&V))freeMiss+=choose(R,r);continue;}
   if(cost(t)<=s)signatures.push([t,+( !(a&V) )]);
  }
  if(!signatures.length)continue;
  const options=new Map([[0,0]]),U=new Set([0n]);
  for(const [t] of signatures)for(const x of [...U]){
   let m=t|x;if(cost(m)<=s)U.add(m);
  }
  optCount+=U.size;
  for(const m of U){
   const [c,z]=counts(m);let b=0,o=0;for(const [t,v] of signatures)if((t&m)===t){b++;o+=v;}
   const k=4096*(track?4*bp(m&has&~cheap)-o:0)+c*64+z;options.set(k,Math.max(options.get(k)??0,b));
  }
  const opt=pareto(options);
  for(let j=0;j<Math.min(choose(R,r),s);j++){
   const N=new Map(D);
   for(const [k,b] of D)for(const [l,w] of opt){
    const c=((k>>6)&63)+((l>>6)&63),z=(k&63)+(l&63),k1=k+l;
    if(c+2*z<=s)N.set(k1,Math.max(N.get(k1)??0,b+w));
   }
   D=pareto(N);
  }
 }
 let cap=-1, low=Infinity;
 const vertexConstant=Math.max(...Array.from({length:k0},(_,i)=>4*[...L].filter(m=>m>>i&1).length-E.filter(m=>m>>i&1).length));
 for(const [k,b] of D){const c=(k>>6)&63,z=k&63,cmax=Math.min(g-2,s-2*z);
  for(let C=c;C<=cmax;C++){
   const rows=159-g-E.length+C+b+free; cap=Math.max(cap,rows);
   if(rows>=154)low=Math.min(low,vertexConstant+2*g+2*C+E.length-7+(track?(k>>12)-80-freeMiss:-b-free));
  }
 }
 return [cap,low];
}


function orbits(n,Qmax){
 const P=[];let M=Array.from({length:n},(_,i)=>i),index=new Map();
 function perms(A,L){if(!A.length){P.push(L);return;}for(const x of A)perms(A.filter(y=>x!==y),[...L,x]);}perms(M,[]);
 let idx=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)index.set((1<<i)|(1<<j),idx++);
 const F=new Map();
 list(n,Qmax,(E,L)=>{
  if(Array.from({length:n},(_,i)=>L.filter(x=>x>>i&1).length).some(x=>x>25))return;
  const K=E.map(e=>M.filter(i=>e>>i&1));let best=Infinity;
  for(const p of P){let mask=0;for(const [i,j] of K)mask|=1<<index.get((1<<p[i])|(1<<p[j]));best=Math.min(best,mask);}
  if(!F.has(best))F.set(best,[E,L.length-1,best]);
 });
 return [...F.values()];
}


const left=[];
let all=0,ruled=0,detail=0;
for(const [E,L,k] of orbits(5,32))for(let g=14;g<=21;g++){
 let [cap,low]=best(g,E,false);all++;
 if(cap>=154&&low<=76){[cap,low]=best(g,E,true);detail++;}
 if(cap<154||low>76)ruled++;else left.push([k,L,g,cap,low]);
}
console.log({all,ruled,detail,remaining:left});
~~~
