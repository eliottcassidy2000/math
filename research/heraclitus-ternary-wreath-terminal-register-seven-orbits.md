# An unmarked seven-orbit decoder for the terminal matrix register

The first complete rung is nine, counting the order-81 tournament group as rung zero. [Gauss](https://github.com/eliottcassidy2000/math/blob/79f76ae26df9bac00b10e3b92c2bf5b4dd62f6c4/research/gauss-ternary-wreath-first-complete-ninth-rung.md), [Hardy](https://github.com/eliottcassidy2000/math/blob/33b9e7feecf8e8713b87d517fff2b6caebfe6946/research/hardy-ternary-wreath-first-complete-rung-nine.md), and [this independent calculation](https://github.com/eliottcassidy2000/math/blob/fd9bed4abdbb262f7b7f618241fcc080cc4ca6ed/research/heraclitus-ternary-wreath-first-complete-ninth-rung.md) agree. This note extracts a different invariant: the seven orbit sizes of the terminal 12-bit binary register are **1, 49, 56, 168, 294, 1176, 2352**. They are all distinct. Given just the orbit size of a register element, one can recover its matrix rank and whether its image lies in the old nine-bit register. No axis, origin of an affine coset, or named basis is needed.

## Orbit census

Let V and W be three-dimensional binary spaces, and let (E) be the nonsplit four-dimensional module for J=GL₃(2) with exact sequence V→E→F₂. The terminal register (E⊗W) can be viewed as maps W*→E. The right GL(W) is transitive on all maps having a fixed image S of dimension r: two surjections onto S differ by a domain basis change. There are (8−1)(8−2)…(8−2^(r−1)) such maps. It remains to find the left J-orbits on possible images.

The nontrivial affine coset E\V has eight points. J acts transitively on it: a fixed point would split the extension, and any nontrivial orbit has size ≥7 because J is simple with order divisible by 7, so it cannot embed in S₆ or less. Two orbits of size ≥7 cannot fit. A point stabilizer has order 21 and contains a 7-cycle on the remaining seven points (nonidentity elements of order 7 act faithfully). Hence the affine action is doubly transitive.

* Lines in E: seven in V by the natural projective action, and eight outside by affine transitivity.
* Two-dimensional spaces: seven in V, and twenty-eight outside, since each outside plane meets the affine coset in one unordered pair. The latter are one orbit by double transitivity.
* Three-dimensional spaces: V itself, and fourteen outside, each cutting the affine coset in one affine plane of size four. Their seven parallel directions are acted on transitively. A proper orbit would therefore have seven planes, one per direction. Counting point–plane incidences would give 7·4=28, not divisible by the number eight of affine points. This contradicts transitivity. So all fourteen are in one orbit.

Multiply these image-orbit counts by 7, 42 and 168 respectively for ranks 1, 2 and 3. Conjugation by the normal binary register is trivial on that register itself, and the other complete direct factors act trivially too, so this is also its conjugacy-class census in the terminal group. There are just seven outcomes, so a fixed three-bit report of the orbit suffices and two bits cannot. This prices the *result*; it does not price communication needed to compute it. The union of the four inside-image classes has size 512 and is exactly V⊗W. This recovers the old nine-bit submodule from the underlying conjugacy sizes.

Simple checks on the 4096 registers, without constructing the terminal group:
```js

const id=0x111, dim=3;
const act=(m,v)=>{let r=0;for(let i=0;i<dim;i++)if(v>>i&1)r^=(m>>(dim*i))&7;return r;};
const mul=(m,n)=>[0,1,2].reduce((s,i)=>s|(act(m,(n>>(dim*i))&7)<<(dim*i)),0);
const tr=m=>{let r=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(m>>(3*i+j)&1)r|=1<<(3*j+i);return r;};
const gen=[2|(4<<3)|(1<<6),id^8];
const mi=gen.map(m=>{for(let n=0;n<512;n++)if(mul(m,n)===id)return n;});
const reps=gen.map((m,i)=>({W:Array.from({length:3},(_,j)=>act(m,1<<j)),D:Array.from({length:3},(_,j)=>act(tr(mi[i]),1<<j))}));
function pivots(rows){const P=new Map();for(let r of rows){while(r){const j=31-Math.clz32(r);if(P.has(j))r^=P.get(j);else{P.set(j,r);break;}}}return P;}
function equations(){
 let d=new Map([[id,[0,0,0]]]),q=[id],rows=[];
 for(const k of q)for(let i=0;i<2;i++){
  const l=mul(gen[i],k), a=d.get(k), b=Array.from({length:3},(_,j)=>{let z=1<<(3*i+j);for(let h=0;h<3;h++)if(reps[i].W[h]>>j&1)z^=a[h];return z;});
  if(!d.has(l)){d.set(l,b);q.push(l);}else d.get(l).forEach((x,j)=>rows.push(x^b[j]));
 }
 return [q.length, 6-pivots(rows).size, rows];
}
function hom(X,Y){let rows=[];for(const g of reps)for(let i=0;i<3;i++)for(let j=0;j<3;j++){let z=0;for(let k=0;k<3;k++)if(g[X][i]>>k&1)z^=1<<(3*k+j);for(let k=0;k<3;k++)if(g[Y][k]>>j&1)z^=1<<(3*i+k);rows.push(z);}return 9-pivots(rows).size;}

const pop=x=>{let s=0;for(;x;x&=x-1)s^=1;return s;};
const forbidden=new Set(Array.from({length:8},(_,v)=>(act(gen[0],v)^v)|((act(gen[1],v)^v)<<3)));
const z=Array.from({length:64},(_,x)=>x).find(x=>!forbidden.has(x)&&equations()[2].every(r=>!pop(r&x)));
const eAct=(i,x)=>act(gen[i],x&7)^((x&8)?8^((z>>(3*i))&7):0);
const mapLeft=(i,x)=>[0,1,2].reduce((r,j)=>r|(eAct(i,(x>>(4*j))&15)<<(4*j)),0);
const mapRight=(i,x)=>[0,1,2].reduce((r,j)=>{let u=0;for(let k=0;k<3;k++)if(gen[i]>>(3*j+k)&1)u^=(x>>(4*k))&15;return r|(u<<(4*j));},0);
const seen=new Set(),sizes=[];
for(let x=0;x<4096;x++)if(!seen.has(x)){const q=[x];seen.add(x);for(const y of q)for(const i of [0,1])for(const k of [mapLeft,mapRight]){const u=k(i,y);if(!seen.has(u)){seen.add(u);q.push(u);}}sizes.push(q.length);}
if(z!==32||sizes.sort((a,b)=>a-b).join()!=='1,49,56,168,294,1176,2352')throw Error('orbits');

```
