# Fault tolerance on both reciprocal signs: joint and separate optima differ

The [critical Brier coverage frontier](https://github.com/eliottcassidy2000/math/blob/770f9d3ac5c2ae2b13a8f031cff0853cabd968d8/research/shannon-riesel-critical-wheel-signed-brier-pareto.md) optimizes ordinary coverage on minus and plus sheets. Here we count phases which remain covered **on both signs after any one prime guard is erased**. Each sign must individually have at least two distinct guards at that phase. This is stronger than maximizing the sum of double-covered phases across the two sheets, because the two robust sets may differ.

Let U,V be the ordinary coverage masks for minus and plus, D,E the respective double-coverage masks. We optimize either J=|D∩E| or S=|D|+|E|, and in each case maximize ordinary common coverage |U∩V| as a secondary objective.

There are two conventions: odd-order mixed primes can be used on the minus side only (one-sided model), or all odd-order primes are disallowed (strict self-dual model). The sharp optima are:
```
period model       max J (ordinary both)   max S (ordinary both)
24     one-sided        6 (8)                22 (8)
80     one-sided       19 (32)               74 (32)
112    one-sided       26 (44)              100 (42)
24     strict           3 (8)                16 (8)
80     strict          16 (32)               65 (28)
112    strict          22 (40)               90 (41)
```
The secondary count is attained jointly with the stated primary optimum, not necessarily the greatest possible ordinary common coverage by itself.

There is a genuine marked-placement change: in the one-sided q=5 case the unique pure dyadic type attaining max J has phases (0,1,1,1) at orders 2,4,8,16, whereas max S needs the type (0,1,1,0). At q=7 there are two types for max J, neither reaches max S; the latter again uses (0,1,1,0). Thus separate robustness bounds cannot be composed to prove pointwise simultaneous robustness. The same named prime tests must occur at the same exponent.

## Exact four-mask DP

Use the rooted binary tree of dyadic residues. A sign flip on an even-order guard exchanges its sibling at the same depth, fixing the odd column; this commutes with rooted-tree symmetries. Canonically classify the pure dyadic placements (6,26,26 types). In each odd column enumerate inclusion or exclusion of each mixed prime, and where included, every admissible dyadic phase. For a newly added minus mask x update D→D union (U intersect x) and U→U union x. Perform the same on the plus masks. An odd-order guard has a zero plus mask (and is omitted altogether in the strict model). These operations keep the exact threshold-two information without storing higher multiplicities.

For each subset of the mixed inventory retain the best column score 1000·J+|U∩V|, or separately 1000·S+|U∩V|. Then distribute the named subsets among q odd columns by disjoint-subset dynamic programming. All guards are used exactly once. The multiplier 1000 is larger than the full period, so this lexicographic objective is exact. No independence assumption between signs is made.

```js
const A=(()=>{
const out=[],pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(const {q,a,B} of [{q:3,a:3,B:[0,2,3]},{q:5,a:4,B:[0,1,2,3,4]},{q:7,a:4,B:[0,1,2,2,3,4,4]}]){
 const n=1<<a,m=B.length,full=(1<<m)-1,all=(1<<n)-1,types=new Map;
 function sig(R,k=0,r=0){let mark=k>0&&R[k-1]===r?"1":"0";if(k===a)return mark;return mark+"("+[sig(R,k+1,r),sig(R,k+1,r+(1<<k))].sort().join(",")+")";}
 function f(k,R){if(k>a){let s=sig(R);if(!types.has(s))types.set(s,{R,orbit:0});types.get(s).orbit++;return;}for(let r=0;r<(1<<k);r++)f(k+1,[...R,r]);}f(1,[]);
 const rows=Array.from({length:a+1},(_,b)=>Array.from({length:1<<b},(_,r)=>Array.from({length:n},(_,y)=>y).reduce((s,y)=>s|(y%(1<<b)===r?1<<y:0),0)));
 let results=[];
 for(const {R,orbit} of types.values()){
  let u=0,v=0,du=0,dv=0;for(let i=0;i<a;i++){let x=rows[i+1][R[i]],y=rows[i+1][(R[i]+(1<<i))%(1<<(i+1))];du|=u&x;u|=x;dv|=v&y;v|=y;}
  const C=new Int32Array(full+1).fill(-1),S=new Int32Array(full+1).fill(-1);
  function walk(i,M,u,v,du,dv){if(i===m){const val=1000*pc(du&dv)+pc(u&v),s=1000*(pc(du)+pc(dv))+pc(u&v);if(val>C[M])C[M]=val;if(s>S[M])S[M]=s;return;}
   walk(i+1,M,u,v,du,dv);const b=B[i];
   for(let j=0;j<1<<b;j++){const x=rows[b][j],y=b?rows[b][(j+(1<<(b-1)))%(1<<b)]:0;walk(i+1,M|(1<<i),u|x,v|y,du|(u&x),dv|(v&y));}
  }
  walk(0,0,u,v,du,dv);
  function dp(C){let d=Array(full+1).fill(-Infinity);d[0]=0;for(let j=0;j<q;j++){let next=Array(full+1).fill(-Infinity);for(let M=0;M<=full;M++)for(let X=M;;X=(X-1)&M){next[M]=Math.max(next[M],d[M^X]+C[X]);if(!X)break;}d=next;}return d[full];}
  results.push({R,orbit,joint:dp(C),sum:dp(S)});
 }
 const j=Math.max(...results.map(x=>x.joint)),s=Math.max(...results.map(x=>x.sum));out.push({q,a,types:types.size,joint:[Math.floor(j/1000),j%1000],sum:[Math.floor(s/1000),s%1000],jwin:results.filter(x=>x.joint===j),swin:results.filter(x=>x.sum===s)});
}
return out;})();
const B=(()=>{
const out=[],pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(const {q,a,B:BB} of [{q:3,a:3,B:[0,2,3]},{q:5,a:4,B:[0,1,2,3,4]},{q:7,a:4,B:[0,1,2,2,3,4,4]}]){
 const B=BB.filter(b=>b>0),n=1<<a,m=B.length,full=(1<<m)-1,all=(1<<n)-1,types=new Map;
 function sig(R,k=0,r=0){let mark=k>0&&R[k-1]===r?"1":"0";if(k===a)return mark;return mark+"("+[sig(R,k+1,r),sig(R,k+1,r+(1<<k))].sort().join(",")+")";}
 function f(k,R){if(k>a){let s=sig(R);if(!types.has(s))types.set(s,{R,orbit:0});types.get(s).orbit++;return;}for(let r=0;r<(1<<k);r++)f(k+1,[...R,r]);}f(1,[]);
 const rows=Array.from({length:a+1},(_,b)=>Array.from({length:1<<b},(_,r)=>Array.from({length:n},(_,y)=>y).reduce((s,y)=>s|(y%(1<<b)===r?1<<y:0),0)));
 let results=[];
 for(const {R,orbit} of types.values()){
  let u=0,v=0,du=0,dv=0;for(let i=0;i<a;i++){let x=rows[i+1][R[i]],y=rows[i+1][(R[i]+(1<<i))%(1<<(i+1))];du|=u&x;u|=x;dv|=v&y;v|=y;}
  const C=new Int32Array(full+1).fill(-1),S=new Int32Array(full+1).fill(-1);
  function walk(i,M,u,v,du,dv){if(i===m){const val=1000*pc(du&dv)+pc(u&v),s=1000*(pc(du)+pc(dv))+pc(u&v);if(val>C[M])C[M]=val;if(s>S[M])S[M]=s;return;}
   walk(i+1,M,u,v,du,dv);const b=B[i];
   for(let j=0;j<1<<b;j++){const x=rows[b][j],y=b?rows[b][(j+(1<<(b-1)))%(1<<b)]:0;walk(i+1,M|(1<<i),u|x,v|y,du|(u&x),dv|(v&y));}
  }
  walk(0,0,u,v,du,dv);
  function dp(C){let d=Array(full+1).fill(-Infinity);d[0]=0;for(let j=0;j<q;j++){let next=Array(full+1).fill(-Infinity);for(let M=0;M<=full;M++)for(let X=M;;X=(X-1)&M){next[M]=Math.max(next[M],d[M^X]+C[X]);if(!X)break;}d=next;}return d[full];}
  results.push({R,orbit,joint:dp(C),sum:dp(S)});
 }
 const j=Math.max(...results.map(x=>x.joint)),s=Math.max(...results.map(x=>x.sum));out.push({q,a,types:types.size,joint:[Math.floor(j/1000),j%1000],sum:[Math.floor(s/1000),s%1000],jwin:results.filter(x=>x.joint===j),swin:results.filter(x=>x.sum===s)});
}
return out;})();
if(String(A.map(x=>x.joint.join(",")))!=="6,8,19,32,26,44"||
 String(A.map(x=>x.sum.join(",")))!=="22,8,74,32,100,42"||
 String(B.map(x=>x.joint.join(",")))!=="3,8,16,32,22,40"||
 String(B.map(x=>x.sum.join(",")))!=="16,8,65,28,90,41")throw Error("frontier");
```

This extends the [same-sign critical fault law](https://github.com/eliottcassidy2000/math/blob/f6e1aedabdea9f599182e2f02314184e8655c036/research/riesel-critical-factorial-covers-erasure-and-hole-topology.md), [maximum-double dyadic shape](https://github.com/eliottcassidy2000/math/blob/183b23714f81386b0d1f1ea140ccd0c039c18823/research/riesel-critical-max-double-coverage-unique-dyadic-pattern.md) and [marked reciprocal CRT topology](https://github.com/eliottcassidy2000/math/blob/a0fb4d148a15505e5493f8735ef5792247a71caf/research/riesel-24-crt-rectangularizations-torus-slicing.md). The count concerns finite wheel robustness for a common mantissa, not the existence of a globally minimal Brier number.
