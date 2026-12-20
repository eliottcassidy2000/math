# Global large-prime cap-nine bounds at depths four and five

Here the wheel is 105, every input half-gap is at most nine, every marked depth-d output cell is a strictly positive multiple of three, and one extra prime p coprime to 105 is avoided by all lifted sites. Let L_d(p) denote maximum terminal-state displacement and N_d(p) the maximum appended-cell count. The following formulas allow every coarse start, entry, exit, and possible choice of component; they do not require a walk to be confined.

For a seam set S write g(S,p) for the largest circular gap between p^(-1)S modulo 105. For d=4 there is one recurrent component, with S4={4,101}. For d=5 there is a reversal pair of 66-state components, with seam set S_L for either orientation, and a separate 18-state component with seam set S_S. Reflections give the same g. Then, with absolute errors,
```
L4(p)=p g(S4,p)+O(1)
N4(p)=(22/105) p g(S4,p)+O(1)
L5(p)=p max(g(S_L,p),g(S_S,p))+O(1)
N5(p)=(p/105) max(19 g(S_L,p),18 g(S_S,p))+O(1).
```
No ordered pair of distinct depth-five recurrent components is joined by a directed path. Thus, unlike the [depth-three global law](https://github.com/eliottcassidy2000/math/blob/9c659a294a2c4bf0a2a5d2e0112bc3bad51df2eb/research/littlewood-gilbreath-cap-nine-global-bridge-span.md), there is no leading-order switching improvement.

At depth four the span coefficient ranges from 53 (classes 16 and 89) to 104 (classes 8 and 97). Indeed the two cut indices differ by ±8p^(-1) modulo 105. The maximal-density circuit does **not** have one lap: the best one-lap circuit has 21 cells, while a two-lap circuit has 44. At depth five the cell-density rates are 19/105 on the large components and 18/105 on the small component. The small component strictly wins both the span and the cell comparisons in exactly the six classes 2,22,31,74,83,103; there is no class in which its longer span is offset by its lower density. The depth-five global span coefficient ranges from 12 to 51.

## Proof

Build the last-d-gap graph from the [deeper mandatory-seam replay](https://github.com/eliottcassidy2000/math/blob/764b29bf412c3689d38bac33b9030456e14c6b2d/research/shannon-gilbreath-depth-four-five-wheel-mandatory-seams.md). Two consecutive depth-(d−1) values must agree modulo three but be distinct integers; that is exactly the positive output condition. Inspect all three residue branches, none of which can communicate. The only recurrent components are the four listed above, all in branch zero. For each component, breadth-first search starting simultaneously from all of its vertices finds no other recurrent component at the same depth. Thus only bounded acyclic entry/exit portions are lost by imposing confinement.

The simple-cycle census, recorded as displacement:cell count with multiplicity, is
```
d=4,162: 105:21 x8; 210:41 x16, 210:44 x4;
           315:62 x16, 315:64 x8.
d=5,66 (each): 105:17 x4, 105:19 x4; 210:36 x4.
d=5,18: 105:18 x1.
```
Erasing cycles bounds the cells by the best cycle ratio times the span plus a bounded remainder. The [confined seam law](https://github.com/eliottcassidy2000/math/blob/20aac2eec175238bce6e6436e6785f8311d3b676/research/fermat-gilbreath-wheel-mandatory-seams-sharp-large-prime-span.md) gives the matching span bound. Its lower construction uses prescribed edges crossing the fine forbidden sites strictly between consecutive mandatory stops; those reservations are separated by p minus O(1). Join any two prescribed vertices via the densest anchor. At depth four also route via a displacement-105 anchor before the densest anchor, and take zero or one 105-lap to correct the parity of the displacement still needed. The rest of the required displacement is a sufficiently large nonnegative multiple of 210, filled entirely with densest laps. At depth five the densest anchors already have displacement 105. The number of reserved sites is at most 104 and all connector lengths are bounded, so both lower estimates follow. The separation used here is for a single extra prime; simultaneous nearby forbidden sites from two primes pose a different problem.

These calculations give the exact leading amplitudes for a bounded-gap wheel model. They give upper bounds for actual prime runs satisfying the sieve hypotheses, not matching existence results or uniform estimates when the half-gap cap grows.

## Replay

```js
const laps=(d,R)=>{
const W=105,mod=x=>(x%W+W)%W,gcd=(a,b)=>b?gcd(b,a%b):a,unit=x=>gcd(mod(x),W)===1,B=10**d,B0=B/10;
const D=a=>{while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];};
const G=new Map();
function seed(u,a,key){if(a.length===d){const k=D(a);if(k%3!==R)return;const edges=[];for(let b=1;b<=9;b++)if(unit(u+b)){const e=D([...a.slice(1),b]);if(e%3===R&&e!==k)edges.push([mod(u+b)*B+(key%B0)*10+b,b]);}G.set(u*B+key,edges);return;}
for(let b=1;b<=9;b++)if(unit(u+b))seed(mod(u+b),[...a,b],key*10+b);}
for(let u=0;u<W;u++)if(unit(u))seed(u,[],0);
let I=new Map(),L=new Map(),stack=[],on=new Set(),c=0,groups=[];
function go(v){I.set(v,c);L.set(v,c++);stack.push(v);on.add(v);for(let [w]of G.get(v)){if(!I.has(w)){go(w);L.set(v,Math.min(L.get(v),L.get(w)));}else if(on.has(w))L.set(v,Math.min(L.get(v),I.get(w)));}if(L.get(v)===I.get(v)){let arr=[],w;do{w=stack.pop();on.delete(w);arr.push(w);}while(w!==v);if(arr.length>1)groups.push(arr);}}
for(let v of G.keys())if(!I.has(v))go(v);
const result=groups.map(a=>{const V=new Set(a),E=a.flatMap(v=>G.get(v).filter(([w])=>V.has(w)).map(([w,d])=>[Math.floor(v/B),d])),seams=[...new Set(a.map(v=>Math.floor(v/B)))].sort((a,b)=>a-b).filter(r=>E.every(([u,d])=>mod(r-u)===0||mod(r-u)>=d));let m=0;
for(let x=0;x<11;x++){let j=0;while(j<12&&!seams.some(r=>(r+x+j*105)%11===0))j++;m=Math.max(m,j);}
return [a.length,E.length,seams,m];});
return {B,G,groups,result};
};
const z={};for(const d of [4,5]) {
 if(laps(d,1).groups.length||laps(d,2).groups.length)throw Error('nonzero lane');
const {B,G,groups,result}=laps(d,0);
const R=groups.map(C=>new Set(C)), hit=[];let i=0;
const stats=groups.map(C=>{const A=new Map(),S=new Set(C);
for(const s of C){const used=new Set([s]);
 const rec=(u,w,c)=>{for(const [v,h]of G.get(u)){if(v===s){const k=(w+h)+":"+(c+1);A.set(k,(A.get(k)??0)+1);}else if(v>s&&S.has(v)&&!used.has(v)){used.add(v);rec(v,w+h,c+1);used.delete(v);}}};rec(s,0,0);
}
return [...A.entries()].sort((a,b)=>parseInt(a[0])-parseInt(b[0]));
});
for(const C of R){const todo=[...C],T=new Set(todo);for(const u of todo)for(const [v,h]of G.get(u))if(!T.has(v)){T.add(v);todo.push(v);}hit.push(R.flatMap((D,j)=>i!==j&&[...D].some(v=>T.has(v))?[j]:[]));i++;}
z[d]={result,stats,hit};}
console.log(JSON.stringify(z));
const v=z;
const stats=Object.entries(v).map(([d,{result}])=>{
 const rows=[];for(let p=1;p<105;p++)if(![3,5,7].some(q=>p%q===0)){
  const g=result.map(([, ,s])=>{const a=Array.from({length:105},(_,k)=>k).filter(k=>s.includes(k*p%105));return Math.max(...a.map((k,i)=>(a[i+1]??a[0]+105)-k));});
  rows.push([p,Math.max(...g),Math.max(...g.map((x,i)=>x*(d==="4"?22:i===2?18:19))),g]);
 } return [d,rows];});
console.log(JSON.stringify(stats));
```
