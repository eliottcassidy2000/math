# Mixed periodic cold drift is divisible by the primorial through 59

This extends the [structural 7-wheel veto](https://github.com/eliottcassidy2000/math/blob/2a70e46a77aa1adfb2dab809fc2bff89a6ae2920/research/ramanujan_gilbreath_periodic_cold_drift_veto_210.md). A fixed mixed ±2 word of period length l with nonzero full-gap drift d, if it survives every repeat on wheels through 59, satisfies **59# | d**. Thus its period has length at least **961380175077106319537**. Any mixed nonzero-drift period below that bound is ruled out on actual prime labels larger than 59 after 59 identical repeats. It says nothing about nonperiodic words.

## Local center automaton and product certificate

At each p≥7, assume p does not divide d. If p divides l, an affine phase fills the wheel directly. Otherwise a=d/(2l) is nonzero, and the quadratic phase images have one orientation. Normalize the missing residue to 0 and divide centers by a. Each normalized center x is in S_p={x: −x is a nonzero nonsquare}. The sign-s transition is (x,y)↦(y,2y−x−2+2s/a), provided the new center is in S_p. Test a up to sign; negating all gap changes is a symmetry of the ordinary wheel graph by negating labels and gaps.

Synchronize these transitions with the smaller wheels q∈{3,5,7,11,13}, using only q<p. In the ordinary wheel use half-label and half-gap (x,h), update (x+h,h+s) and reject zero labels. A survivor of indefinite repeats is a closed mixed walk in the product: choose a common number of repeats bringing all its finite states back. To find such a walk it suffices to ask whether any strong component has internal edges of both signs. If it does, a closed walk traversing both edges exists; if it does not, no closed walk is mixed. Pruning elsewhere is exact, including *before* each synchronization, because projection of a mixed closed walk is still mixed.

Every p=7,…,59 and every a up to sign fails. The largest number of smaller-wheel products needed until every a is eliminated, starting from the center graph, is:
```
p       7 11 13 17 19 23 29 31 37 41 43 47 53 59
depth   2  1  3  3  3  3  3  3  3  4  4  4  4  3
```
Thus every such p divides the drift. The original 3-and-5 argument and gap parity add the remaining primes. A period missing one of the congruences fails some wheel ≤59, and the quadratic phase polynomial visits every period class modulo that prime within 59 repeats.

## Replay (plain JavaScript)

```js
function go(p){
 const mod=(x,p)=>(x%p+p)%p;
 function DFA(p,a){
 let Q=new Set(Array.from({length:p},(_,i)=>i*i%p)),S=Array.from({length:p},(_,i)=>i).filter(c=>!Q.has(mod(-c,p))),inv=Array.from({length:p},(_,i)=>i).find(i=>i*a%p===1);
 return S.flatMap(x=>S.map(y=>[0,1].map(s=>{let z=mod(2*y-x+(2*s-1)*2*inv-2,p);return S.includes(z)?S.indexOf(y)*S.length+S.indexOf(z):-1})))
 }
 function wheel(p){return Array.from({length:(p-1)*p},(_,i)=>{let x=Math.floor(i/p)+1,h=i%p;const X=(x+h)%p;return [0,1].map(s=>X?(X-1)*p+mod(h+2*s-1,p):-1)})}
 function trim(E){let n=E.length,I=Array.from({length:n},()=>[]),deg=E.map(e=>e.filter(x=>x>=0).length);for(let i=0;i<n;i++)for(let v of E[i])if(v>=0)I[v].push(i);let ind=I.map(e=>e.length),out=[],dead=new Uint8Array(n);for(let i=0;i<n;i++)if(!(ind[i]&&deg[i])){dead[i]=1;out.push(i)}for(let z=0;z<out.length;z++){const i=out[z];for(let v of E[i])if(v>=0&&(--ind[v]===0)&&!dead[v]){out.push(v);dead[v]=1}for(let v of I[i])if((--deg[v]===0)&&!dead[v]){out.push(v);dead[v]=1}}const ids=new Int32Array(n).fill(-1),keep=[];for(let i=0;i<n;i++)if(!dead[i]){ids[i]=keep.length;keep.push(i)}return keep.map(i=>E[i].map(v=>v>=0?ids[v]:-1));}
 function mixed(E){
 const V=E.length,R=Array.from({length:V},()=>[]),order=[],seen=new Uint8Array(V),g=new Int32Array(V).fill(-1);
 for(let i=0;i<V;i++)for(let j of E[i])if(j>=0)R[j].push(i);
 for(let i=0;i<V;i++)if(!seen[i]){let q=[i];seen[i]=1;while(q.length){const u=q.at(-1);if(seen[u]<3){let v=E[u][seen[u]++-1];if(v>=0&&!seen[v]){seen[v]=1;q.push(v)}}else{order.push(q.pop())}}}
 let good=[],c=0;for(let i of order.reverse())if(g[i]<0){let q=[i],nodes=[i];g[i]=c;while(q.length){let u=q.pop();for(let v of R[u])if(g[v]<0){g[v]=c;q.push(v);nodes.push(v)}}let bits=0;for(let u of nodes)for(let j=0;j<2;j++)if(E[u][j]>=0&&g[E[u][j]]===c)bits|=1<<j;good[c++]=bits===3;}
 const ids=new Int32Array(V).fill(-1),keep=[];for(let i=0;i<V;i++)if(good[g[i]]){ids[i]=keep.length;keep.push(i)}return keep.map(i=>E[i].map(j=>j>=0&&g[i]===g[j]?ids[j]:-1));}
 function prod(A,B){if(A.length*B.length>3000000)throw new Error("budget");return mixed(trim(A.flatMap(a=>B.map(b=>a.map((v,j)=>v<0||b[j]<0?-1:v*B.length+b[j])))));}
 let out=[];for(let a=1;a<=(p-1)/2;a++){let E=mixed(trim(DFA(p,a))),ns=[E.length];for(let w of [3,5,7,11,13].filter(x=>x<p)){E=prod(E,wheel(w));ns.push(E.length);}
 let branching=E.filter(e=>e[0]>=0&&e[1]>=0).length;
 let pure=[0,1].map(s=>E.filter(e=>e[s]>=0).length);out.push({a,ns,mixed:branching,pure});}
 return out;
}
const expected = [[7,2],[11,1],[13,3],[17,3],[19,3],[23,3],[29,3],
                  [31,3],[37,3],[41,4],[43,4],[47,4],[53,4],[59,3]];
for (const [p,target] of expected) {
  const ans = go(p);
  const depths = ans.map(x => x.ns.indexOf(0));
  if (depths.some(d => d < 0) || Math.max(...depths) !== target)
    throw Error("wheel "+p);
}
```
