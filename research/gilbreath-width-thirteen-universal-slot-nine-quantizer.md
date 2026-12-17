# A universal record-independent quantizer of gap 9

The width-13 pinned four-gram record needs no per-record calibration of the slot-9 observation if it can report one of four ordered bins. **The exact three-cut quantizers have cuts (7,8,t), with t=16,17,18**, where a cut k distinguishes integers at most k from those greater than k. In particular the two bits in the four-symbol report can be computed once and for all from the physical ninth gap. This differs from the [two fixed pairwise comparison bits](https://github.com/eliottcassidy2000/math/blob/02d4e26671074f28fce577dc11fd76442e6c1aaf/research/gilbreath-width-thirteen-sharp-two-fixed-comparisons.md): no other physical gap is read. The report still provides the candidates for decoding.

The four common-wheel witnesses below have ninth-gap pairs (6,8), (8,9), (10,19), and (16,61), all with distinct failure depths. A separating cut must belong to [6,7], {8}, [10,18], and [16,60], respectively. The first three intervals are disjoint. Three cuts therefore require the last cut in [16,18]. The upper test also works with separate starts. A parity or a single monotone threshold is not a substitute for the four-bin measurement.

For the upper bound take the [36 first-hit templates](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). Every template has at least one already fixed candidate ninth gap, at most 16. Thus a collision in its bin bounds the other candidate, so it can be enumerated as an integer. The only possible remaining free value is the common final gap. If the two twelve-letter prefixes first fail at different depths, any counterexample would require a final gap that passes the small prime wheels, which are tested with independently chosen residues (safe relaxation). If both prefixes are still live, reverse the final fold in each prefix to list all final gaps that preserve its wall; a failure-depth mismatch requires a value on exactly one of those lists. If the two prefixes already failed at the same depth, no tail changes the outcome. No imposed search cutoff on unbounded gaps is used.

```js
// K from the linked template replay, with return [...keep.values()].
function test(K,T){
const bin=x=>T.filter(t=>t<x).length;
const wheel=(a,b,V)=>[3,5,7,11,13].every(p=>{
 const ok=w=>{let z=0,m=1;for(const i of w){z=(z+V[i])%p;m|=1<<z;}return m!==(1<<p)-1;};
 function r(i){if(i===V.length)return ok(a)&&ok(b);if(V[i]!=null)return r(i+1);
 for(let j=0;j<p;j++){V[i]=j;if(r(i+1)){V[i]=null;return true;}}V[i]=null;return false;}return r(0);
});
function depth(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;}
function ex(w){const E=[];while(w.length){E.push(w.at(-1));w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}
 let S=new Set([1]);for(const e of E.reverse()){const Z=new Set;for(const x of S){Z.add(e+x);if(e>=x)Z.add(e-x);}S=Z;}return [...S].filter(x=>x>0);}
let fail=[];
for(const [a,b,V0] of K){const V=V0.slice(),A=a[8],B=b[8];if(V[A]==null&&V[B]==null)throw Error("two free");
 const fixed=V[A]??V[B];if(bin(fixed)===T.length)throw Error("unbounded bin");
 const x=V[A]==null?A:V[B]==null?B:-1;
 for(const v of x<0?[0]:Array.from({length:T.at(-1)},(_,i)=>i+1).filter(v=>bin(v)===bin(fixed)&&!V0.includes(v))){
 if(x>=0)V[x]=v;
 if(bin(V[A])!==bin(V[B]))continue;
 const f=V.indexOf(null);if(f<0){if(wheel(a,b,V)&&depth(a.map(i=>V[i]))!==depth(b.map(i=>V[i])))fail.push([a,b,V.slice()]);continue;}
 if(V.lastIndexOf(null)!==f||a.indexOf(f)!==12||b.indexOf(f)!==12)throw Error("not shared free tail");
 const u=a.slice(0,12).map(i=>V[i]),w=b.slice(0,12).map(i=>V[i]),d=depth(u),e=depth(w);
 if(d!==e){if(wheel(a,b,V))fail.push([a,b,V.slice()]);continue;}
 if(d!==13)continue;
 for(const t of new Set([...ex(u),...ex(w)])){if(V.includes(t))continue;V[f]=t;if(wheel(a,b,V)&&depth([...u,t])!==depth([...w,t]))fail.push([a,b,V.slice()]);V[f]=null;}
 }
}
return fail;
}
for(const t of [16,17,18])if(test(K,[7,8,t]).length)throw Error("upper");
const witnesses={"6,8":[[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6],"8,9":[[1,2,4,8,10,8,10,8,9,10,8,10,8],[1,2,4,8,10,8,9,10,8,10,8,10,8],8,6],"10,19":[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6],"16,61":[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4]};
const rec=w=>JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()]);
const off=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
function hit(w){for(let t=0;w.length;t++){if(w[0]!==1)return t;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;}
for(const [s,[a,b,d,e]] of Object.entries(witnesses)){
 if(rec(a)!==rec(b)||hit(a)!==d||hit(b)!==e||d===e||[a[8],b[8]].sort((i,j)=>i-j).join()!==s)throw Error("witness");
 const U=new Set([...off(a),...off(b)]);if(U.size>=29)throw Error("size");
 for(const p of [2,3,5,7,11,13,17,19,23])if(new Set([...U].map(x=>x%p)).size===p)throw Error("wheel");
}
```
