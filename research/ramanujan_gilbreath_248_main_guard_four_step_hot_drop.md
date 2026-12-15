# The early 248-gap guard tolerates four simultaneous downward residue steps

The [three-step hot-drop result](https://github.com/eliottcassidy2000/math/blob/42def9d461cb1b594bd6e8475d5c5d5e9572f1bc/research/weil_gilbreath_248_guard_three_step_hot_drops_same_marks.md) left four steps unverified. With ending offsets relative to prime 191,913,031, the main depth-235 plateau and its drop at +66 still require exactly **one of two original marks** when each hot depth-172 height h is allowed to vary independently over h,h−4,…,max(h mod 4,h−16). The 0/4 heights remain independently free, and the height-2 sites are retained. Thus no hot exact mark is necessary except **either +16=6 or +17=8**. The satellite condition is separate.

Only two tested cells can breach cap four in this enlarged main model: offsets +32 and +34 at depth 235. On the re-sieved actual strip, simultaneously lowering +16 and +17 to (2,4) with all other heights unchanged is already a counterexample to a zero-mark certificate. Conversely pinning either mark excludes every bad completion, even if all the other hot heights and cold switches move together. This is a derivative of the finite raw-prime fixture with a widened supplied envelope, not a proof that later prime rows satisfy an analogous envelope.

For fixed heights (x,y) at +16,+17, the **uniform** early guard is safe for every remaining completion except at (2,4) and (2,0). In particular it is safe at (6,0); replacing the two named checks by the unweighted adjacent sum would merge (6,0) with (2,4), both of sum 6. A single weighted adjacent read x+2y instead distinguishes all six pairs, with the uniform-failure cases giving 2 or 10. This is a decoder for the exact two-mark safety guarantee, not a claim that all completions on the two bad fibers fail.

## Exact shared-input propagation

The earliest input ending offset needed by the main guard is at least −63; use −64…+66. The later two plateaus cannot influence the earlier guard because parents only decrease the ending rank or leave it unchanged. The multivalued diagram pairs the same input choice across every meeting of two parent cones. Its terminal values are exact heights. The failure predicate is the OR of the Boolean height-above-four tests on the guard band. Extract inclusion-minimal failure supports by appending a label to each non-reference branch and dropping supersets at each union. This is exact because fixing a reference mark intersects all minimal supports if and only if it intersects every failing assignment.

The replay adapts the linked three-step implementation. Restricting to the earlier plateau and replacing string apply-cache keys by packed pairs allows the fourth step. It visits 3,185,673 nodes including terminals and intermediate diagrams. The source choice domains are fixed before any composition; we never treat two copies of a shared mark as independently variable.

~~~js
function run(){
const T=4;
const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-64,hi=66;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),H=Math.max(...raw),N=Array(H+1).fill(null),memo=new Map,um=new Map;
function mk(i,F){if(F.every(x=>x===F[0]))return F[0];const k=i+';'+F.join();if(um.has(k))return um.get(k);if(N.length>4500000)throw Error("limit");const z=N.length;N.push({i,F});um.set(k,z);return z;}
const alph=raw.map(h=>h===0||h===4?[h,4-h]:h>4?Array.from({length:Math.min(T,Math.floor(h/4))+1},(_,i)=>h-4*i):[h]);
const pct=a=>N[a]?.i??Infinity;
function op(a,b,ty){if(a>b)[a,b]=[b,a];if(a===b)return ty?a:0;if(b<=H)return ty?a|b:b-a;const k=(a*5000000+b)*2+ty;if(memo.has(k))return memo.get(k);const i=Math.min(pct(a),pct(b)),res=mk(i,alph[i].map((_,j)=>op(pct(a)===i?N[a].F[j]:a,pct(b)===i?N[b].F[j]:b,ty)));memo.set(k,res);return res;}
const hm=new Map;function hot(a){if(a<=H)return +(a>4);if(!hm.has(a))hm.set(a,mk(pct(a),N[a].F.map(hot)));return hm.get(a);}
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const row=alph.map((F,i)=>mk(i,F)), trace=[];let bad=0;
for(let d=0;d<=63;d++){
 for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
  const q=hot(row[j-lo]);if(q){bad=op(bad,q,1);trace.push([j,d]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],0);
}
const mm=new Map, LOC=x=>raw.flatMap((_,i)=>x>>BigInt(i)&1n?[i+lo]:[]);
function min(a){if(a<=H)return a?[0n]:[];if(mm.has(a))return mm.get(a);const {i,F}=N[a],z=1n<<BigInt(i);let all=F.flatMap((id,j)=>min(id).map(x=>j?x|z:x)),M=[];
 for(let x of all){if(M.some(y=>(x&y)===y))continue;M=M.filter(y=>(x&y)!==x);M.push(x);}mm.set(a,M);return M;
}
function restrict(a,x,y,cache){
 if(a<=H)return !!a;
 const v=cache.get(a);if(v!==undefined)return v;
 const {i,F}=N[a];
 const out=i+lo===16?restrict(F[alph[i].indexOf(x)],x,y,cache):
           i+lo===17?restrict(F[alph[i].indexOf(y)],x,y,cache):
           F.some(z=>restrict(z,x,y,cache));
 cache.set(a,out);return out;
}
return {nodes:N.length,trace,min:min(bad).map(LOC),
 table:alph[16-lo].flatMap(x=>alph[17-lo].map(y=>[x,y,restrict(bad,x,y,new Map)]))};
}
const check=run();
if(JSON.stringify(check)!=='{"nodes":3185673,"trace":[[32,63],[34,63]],"min":[[16,17]],"table":[[6,8,false],[6,4,false],[6,0,false],[2,8,false],[2,4,true],[2,0,true]]}')throw Error(JSON.stringify(check));
~~~

The remaining mathematical gap is to derive a sufficiently wide magnitude envelope from prime arithmetic or to replace it with a local invariant preserved by the real prime rows. This result says what can be *assumed less*, not which supplies are already justified.
