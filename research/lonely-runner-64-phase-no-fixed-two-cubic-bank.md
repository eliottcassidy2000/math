# Two fixed cubic patterns still cannot repair the 64-phase clock

The [one-pattern obstruction](https://github.com/eliottcassidy2000/math/blob/fe027232efbeedf32dea78f8115c571b571b9d16/research/lonely-runner-64-phase-no-uniform-single-cubic.md) strengthens: *every two fixed patterns have a common bad antiperiodic mask*, with the singleton and both cubics zero at the same primitive root 11 over F_193. Thus a mask-independent bank needs at least **three** translate patterns. No sufficiency claim is made for three.

Shifts of a cubic are taken modulo 32 up to sign, and the translate family is unchanged up to a unit when any of the three positions is used as origin. Distinct positions yield 155 classes: the 465 unordered pairs 1≤a<b≤31 reduce via
```
(a,b)  ~  (b-a,32-a)  ~  (32-b,32-b+a).
```
Their group of three translations has no fixed triple, since a triple of distinct elements cannot be stabilized by a nontrivial translation in the cyclic 2-group of order 32. If a pattern has a repeated position after reduction, its polynomial is a signed singleton translate. Repetition or coincidence between the two translate classes is covered by the one-pattern result.

For each of the 11,935 unordered pairs of distinct classes, the exact replay produces a witness. The bounded finder uses an invertible xorshift enumeration and meet-in-the-middle modular evaluation. The final four pairs are patched by explicit masks. The verifier does not reuse the finder evaluations: it checks every chosen mask by the direct 32-term polynomials. The same obstruction lifts to arbitrary wider dyadic clocks with these physical stride patterns by repeating the short mask in all slices. It does not restrict two arbitrary off-stride tests at wider clocks or prove the continuous Lonely Runner inequality.

```js
function two(cap){
 const p=193,z=11,w=[1];for(let j=1;j<32;j++)w[j]=w[j-1]*z%p;
 const target=w.reduce((a,b)=>a+b,0)*97%p,A=[];
 for(let k=0;k<2;k++){let T=new Uint16Array(65536);for(let i=1;i<T.length;i++){let b=i&-i;T[i]=(T[i^b]+w[k*16+31-Math.clz32(b)])%p;}A.push(T)}
 const L=A[0],R=A[1],ev=m=>{let y=L[m&65535]+R[m>>>16];return y===target||y===target+193};
 const rep=new Set();for(let a=1;a<32;a++)for(let b=a+1;b<32;b++){
  const t=[a*32+b,(b-a)*32+(32-a),(32-b)*32+(32-b+a)];rep.add(Math.min(...t))}
 const shapes=[...rep].sort((a,b)=>a-b).map(x=>[x>>>5,x&31]),n=shapes.length,flags=new Uint32Array(n*n),W=[];
 let left=n*(n-1)/2,seed=78122097, m=0, tested=0;const sh=new Int32Array(32), hits=new Int32Array(n);
 for(let i=0;i<cap&&left;i++){
  m=seed;m^=m<<13;m^=m>>>17;m^=m<<5;seed=m;if(!ev(m))continue;tested++;
  for(let a=1;a<32;a++)sh[a]=(m>>>a)|(~m<<(32-a));
  let c=0;for(let k=0;k<n;k++){let [a,b]=shapes[k];if(ev(m^sh[a]^sh[b]))hits[c++]=k}
  let u=0;for(let a=0;a<c;a++)for(let b=a+1;b<c;b++){let k=hits[a]*n+hits[b];if(!flags[k]){flags[k]=m>>>0;left--;u++}}
  if(u)W.push(m>>>0);
 }
 const missing=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(!flags[a*n+b])missing.push([shapes[a],shapes[b]]);
 if(n!==155||left!==4||tested!==569771)throw Error("finder");
 const patches=[[[1,7],[5,18],1128425415],[[2,10],[6,24],3872976536],[[3,14],[3,23],2250980322],[[4,11],[6,22],4069812701]];
 for(const [a,b,v] of patches){
  const pos=u=>shapes.findIndex(t=>t[0]===u[0]&&t[1]===u[1]);
  const i=pos(a),j=pos(b);if(i<0||j<=i||flags[i*n+j])throw Error("patch address");
  flags[i*n+j]=v;
 }
 return {n,shapes,flags};
}
}
const {n,shapes,flags}=two(110000000), p=193,z=11,w=[1];
for(let i=1;i<32;i++)w[i]=w[i-1]*z%p;
if(w[31]*z%p!==192)throw Error("root");
const F=(m,i)=>((m>>>(i&31)&1)?1:-1)*(i&32?-1:1);
const V=(m,a,b)=>w.reduce((s,u,i)=>s+u*F(m,i)*F(m,i+a)*F(m,i+b),0)%p;
let checked=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) {
 const v=flags[i*n+j];if(!v||V(v,0,0)||V(v,...shapes[i])||V(v,...shapes[j]))throw Error([i,j,v]);
 checked++;
}
if(checked!==11935)throw Error("pairs");
console.log(checked);

```
