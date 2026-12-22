# Rule30: five-layer doubled-gap graph and exact saturated nilpotent waiting times

2026-12-22. Extends [four-phase short-gap classification](https://github.com/eliottcassidy2000/math/blob/3c800aab8363debd355953a6dcd59a430cbf3e67/research/nemenyi-rule30-short-double-gap-exact-four-phase-grammar.md).

A 5-layer four-phase graph tests two doublings with exactly three ordinary inverse lifts between. Use the same tuple constraints as the earlier theorem, with N=4^5 and m=N/4. Its vertices can be indexed arithmetically: a has N choices; b has 3N/4 choices (different low digit); c shares a mod m with one of three different top digits, d likewise. This gives N*(3N/4)*9=7,077,888 states. Removing every indegree-zero vertex recursively cannot destroy any path to cyclic phase rotation, since such a path extends to a cycle under rotation. Only 2,848 vertices remain. The complete original graph has 8,192,000 arcs and 7,076,433 SCCs. One rotation-stable SCC remains, with 1,456 states, whose cyclic phase quotient has 364 vertices and 458 arcs.

Unlike the four-layer grammar, this component has graph period one, so the earlier parity restriction does not extend by fiat. Exact length searches show no path to phase rotation at parent lengths 3,6,12; a primitive period-24 word works:
```
110000111001111101110110
```
Its forward F orbit is **not** nilpotent: there is a preperiod of 4,344 and a cycle of length 185,040, verified by literal map iteration. Thus the unrestricted witness is not a raw-zero basin witness.

## Exhaustive finite basin waiting times (period <=48)

Every nonconstant necklace first-killed by a given power of F has unique parent F(z); distinct return cycles of a primitive parent yield distinct necklaces up to rotation. Inverse periods never decrease. Therefore starting at constant 1 and omitting all child periods >48 enumerates the entire nilpotent basin with period <=48. There is no need for a global visited list: unique parents and first-kill depths prove no cross-frontier repeats. The computation stops with empty frontier at depth 40,142 (zero excluded). Counts agree exactly with the earlier independently packed census. Each node carries the depth of its preceding period increase; when it doubles this supplies the true elapsed time since the preceding doubling, not the difference of two independent first-period thresholds.

| parent period | basin necklaces | doubling parents | min gap from previous doubling |
|--:|--:|--:|--:|
| 3 | 2 | 1 | first nonconstant doubling |
| 6 | 9 | 2 | 6 |
| 12 | 15 | 2 | 7 |
| 24 | 214 | 3 | 48 |
| 48 | 209388 | 35 | 2063 |

At period 6 the two gaps are 6,7; at 12 they are 7,8; at 24 they are 48,122,130. At 48 the smallest is 2063 (other 34 exact gaps in replay). Thus no actual parent up to and including period 48 can exhibit the unrestricted 5-layer chain. This provides a much sharper **finite** gap profile than t_a>=4a, without claiming a universal 2063 bound, or an impulse center-column result.

Archive connections:
- [September square-sum reflection/rotation chains THM-4510](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054): physical rotation closure determines existence, not merely aggregate chain lengths.
- [Chan–Pak carried physical prefix readers](https://github.com/eliottcassidy2000/math/commit/4d71963d6aed874034028f29ac0b3aded4eaf946): fixed interfaces preserve actual history through an arbitrary prefix; here a predecessor nesting carries the last doubling's depth rather than resetting it at every period.
- [Collatz finite entrance versus continuous escape clock](https://github.com/eliottcassidy2000/math/commit/14337e11251163e005991e74a2d387e803d9be7d): an observed horizon does not determine a waiting-time law. Our saturated fixed-period tree instead gives every exact observed wait.

## Replays

The arithmetic graph uses typed arrays, not a hash map of seven million tuples. First test all possible index/decode roundtrips, then eliminate indegree-zero vertices and run SCCs on the survivor graph.
```js
function large(K){
 const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),m=4**(K-1),N=4*m,L=3*N/4,V=N*L*9;
 const step=(y,s)=>{let t=0;for(let k=0;k<K;k++){let z=G(y,s>>>(2*k)&3);t|=z<<(2*k);y=z>>1}return t};
 const gt=(x,a)=>x+(x>=a?1:0),rk=(x,a)=>x-(x>a?1:0);
 const dec=i=>{let d=i%3;i=(i-d)/3;let c=i%3;i=(i-c)/3;let b=i%L,a=(i-b)/L,bl=b%3,bh=(b-bl)/3; b=4*bh+gt(bl,a&3);return[a,b,a%m+m*gt(c,Math.floor(a/m)),b%m+m*gt(d,Math.floor(b/m))]};
 const enc=(a,b,c,d)=>((a&3)===(b&3)||a%m!==c%m||b%m!==d%m||a===c||b===d)?-1:((a*L+Math.floor(b/4)*3+rk(b&3,a&3))*3+rk(Math.floor(c/m),Math.floor(a/m)))*3+rk(Math.floor(d/m),Math.floor(b/m));
 const T=[0,1].map(y=>Int32Array.from({length:N},(_,i)=>step(y,i)));
 let E=[new Int32Array(V),new Int32Array(V)],deg=new Int32Array(V),arcs=0;
 for(let i=0;i<V;i++){let [a,b,c,d]=dec(i);if(enc(a,b,c,d)!==i)throw Error("index");for(let y=0;y<2;y++){let t=T[y],j=enc(t[a],t[b],t[c],t[d]);E[y][i]=j;if(j>=0){deg[j]++;arcs++}}}
 let queue=new Int32Array(V),h=0,t=0;for(let i=0;i<V;i++)if(!deg[i])queue[t++]=i;
 while(h<t){let v=queue[h++];for(let y=0;y<2;y++){let j=E[y][v];if(j>=0&&!--deg[j])queue[t++]=j}}
 let core=V-t,old=new Int32Array(core),id=new Int32Array(V).fill(-1);for(let i=0,j=0;i<V;i++)if(deg[i]){id[i]=j;old[j++]=i}
 let e=[new Int32Array(core),new Int32Array(core)],D=new Int32Array(core),A=0;
 for(let i=0;i<core;i++)for(let y=0;y<2;y++){let j=E[y][old[i]],k=j<0?-1:id[j];e[y][i]=k;if(k>=0){D[k]++;A++}}
 let off=new Int32Array(core+1);for(let i=0;i<core;i++)off[i+1]=off[i]+D[i];let back=new Int32Array(A),ptr=off.slice();for(let i=0;i<core;i++)for(let y=0;y<2;y++){let j=e[y][i];if(j>=0)back[ptr[j]++]=i}
 let seen=new Uint8Array(core),order=new Int32Array(core),count=0,stack=new Int32Array(core),next=new Uint8Array(core);
 for(let i=0;i<core;i++)if(!seen[i]){let sp=1;stack[0]=i;next[0]=0;seen[i]=1;while(sp){let v=stack[sp-1],s=next[sp-1];if(s<2){next[sp-1]++;let u=e[s][v];if(u>=0&&!seen[u]){seen[u]=1;stack[sp]=u;next[sp++]=0}}else{order[count++]=v;sp--}}}
 let comp=new Int32Array(core).fill(-1),sizes=[],first=[];
 for(let j=core-1;j>=0;j--){let i=order[j];if(comp[i]>=0)continue;let k=sizes.length,sp=1,c=0;stack[0]=i;comp[i]=k;while(sp){let v=stack[--sp];c++;for(let z=off[v];z<off[v+1];z++){let u=back[z];if(comp[u]<0){comp[u]=k;stack[sp++]=u}}}sizes.push(c);first.push(i)}
 const rot=i=>{let[a,b,c,d]=dec(i);return enc(b,c,d,a)},canon=i=>{let r=i;for(let h=0;h<3;h++){i=rot(i);r=Math.min(r,i)}return r};
 let good=[];for(let j=0;j<sizes.length;j++){let i=first[j],r=id[rot(old[i])];if(r>=0&&comp[r]===j)good.push(j)}
 let quot=[];for(let k of good){let reps=[];for(let i=0;i<core;i++)if(comp[i]===k&&old[i]===canon(old[i]))reps.push(old[i]);let rid=new Map(reps.map((x,i)=>[x,i]));let Q=reps.map(x=>{let i=id[x];return [0,1].map(y=>{let j=e[y][i];if(j<0||comp[j]!==k)return null;let w=old[j],r=canon(w),h=0,t=r;while(t!==w){t=rot(t);h++}return {y,v:rid.get(r),h}}).filter(Boolean)});quot.push({size:sizes[k],Q})}
 return{K,V,arcs,core,scc:sizes.length+t,quot}
}

const R=large(5);
if(R.V!==7077888||R.arcs!==8192000||R.core!==2848||R.scc!==7076433||R.quot.length!==1||R.quot[0].size!==1456||R.quot[0].Q.length!==364||R.quot[0].Q.reduce((s,e)=>s+e.length,0)!==458)throw Error("five-layer census");
console.log({sizes:R.quot.map(q=>q.size)});
```

Saturated finite-period tree and exact gap histograms:
```js
function actual(cap=48){
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function canon(w){let N=w.length,W=w+w,i=0,j=1,k=0;while(i<N&&j<N&&k<N){let a=W[i+k],b=W[j+k];if(a===b){k++;continue}if(a>b){i=i+k+1;if(i===j)i++}else {j=j+k+1;if(i===j)j++}k=0}let l=Math.min(i,j);return W.slice(l,l+N);}
function lift(w){let f=[0,1,2,3];for(let i=0;i<w.length;i++){let y=+w[i];for(let j=0;j<4;j++)f[j]=G(y,f[j])}let seen=0,out=[];for(let a=0;a<4;a++){let path=[],s=a;while(!path.includes(s)&&!(seen>>s&1)){path.push(s);s=f[s]}let j=path.indexOf(s);if(j>=0){let z="",t=s;for(let i=j;i<path.length;i++)for(let y of w){t=G(+y,t);z+=t>>1}out.push(z)}for(let t of path)seen|=1<<t}return out}
let W=[["1",0]],k=1,hist={},doub={},qual={},examples={},gaps={};while(W.length){let T=[];for(let [w,last] of W){let n=w.length;hist[n]=(hist[n]??0)+1;let ls=lift(w),d=ls.find(z=>z.length===2*n);if(d&&n>1){doub[n]=(doub[n]??0)+1;if(n>=6){let g=k+1-last;let p=gaps[n]??{min:Infinity,hist:{}};p.min=Math.min(p.min,g);p.hist[g]=(p.hist[g]??0)+1;gaps[n]=p;}let Z=[d];for(let j=0;j<3;j++)Z=Z.flatMap(lift).filter(z=>z.length===2*n);if(Z.some(z=>lift(z).some(t=>t.length===4*n))){qual[n]=(qual[n]??0)+1;if(!examples[n])examples[n]={k,w}}}for(let v of ls)if(v.length<=cap)T.push([canon(v),v.length>n?k+1:last])}W=T;k++}
return {cap,k,hist,doub,qual,examples,gaps};
}

const r=actual(48);
if(r.k!==40142||r.hist[48]!==209388||r.doub[48]!==35||r.gaps[48].min!==2063||r.gaps[24].min!==48||r.gaps[12].min!==7||r.gaps[6].min!==6||Object.keys(r.qual).length)throw Error("basin census");
console.log(JSON.stringify(r));
```
