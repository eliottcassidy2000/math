# Even reflected CRT: four thresholds and a sharp repair budget

This extends the [odd off-grid delay](https://github.com/eliottcassidy2000/math/blob/0e2e401db3189e599bcff197131585750ed0a042/research/lonely-runner-reflected-crt-off-grid-torsion-and-primitive-band.md). The even case can gain torsion while recovering rank, then lose it one threshold later. See the [marked clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/self-reference-versus-named-arithmetic-clock.md) for the distinction between rank and an integral certificate.

Take even q≥10 and coprime r≥q+5, with speeds 1 and v≡−1 mod q, v≡1 mod r. Use the inclusive threshold (r+s)/(qr). After folding reflection (so the table omits the q−(q/2+1) free factors due to unfolding), the exact cokernels are:

| s | q=4h | q=4h+2 |
|---:|---|---|
| 0 | Z/h | Z/h |
| 1 | Z | Z ⊕ Z/h |
| 2 | Z/(h−1) | Z/h |
| 3 | 0 | 0 |

In particular the 14×47 reflected chart first saturates after the aligned threshold 47/658 at **50/658**, already before the complete two-length band; its rational rank is unchanged from 49/658. At q=4h≥12 the integral lattice gains order-(h−1) torsion at s=2 despite having none at s=1.

**Proof.** At s=0 all excluded 2-windows occur and physical column y=0 gives an extra 1-window at orbit zero. At s=1,2,3 the short 2-window slab covers every start since its physical width r−2s+1≥q. Longer 3-windows occur precisely at y=0 and ±j for 1≤j<s. In the row coordinate scaled by r⁻¹ their centers are r⁻¹y. The triple at 0 folds to an already available short path interval {0,1}. The ordinary 2-window quotient has one even generator E and one odd generator O by adjacent-window subtraction. Its relation is hE+(h−1)O if q=4h; hE+hO if q=4h+2. This is the [aligned path formula](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/research/lonely-runner-reflected-crt-all-aligned-thresholds.md) without its exceptional mark. At s=0 that 1-window kills O by comparison with {0,1}. For j=1,2 the center c=r⁻¹j is neither fold turn, since its gcd with q is 1 or 2. The 3-window folds to three distinct rows, and matching it to a short window kills the added endpoint orbit. Fold preserves parity, so the j=1 pair kills E and the j=2 pair kills O. This gives the table.

**Minimal targeted repair at other lengths.** Suppose every short exclusion interval of length k<q/2 is available and length k+1 columns can be chosen at any start. Use the ordinary reflected quotient with d surviving residue generators and its one relation with coefficients c_i=floor((q/2−i)/k). The sharp number of additional columns to saturate is d−1 if at least one coefficient is a unit, and d otherwise (zero if d=0). Each longer column differs from a shorter one by zero or one orbit unit, so it can kill only one surviving generator. Conversely a cyclic gap of at least k outside any named orbit gives a short window whose extension kills exactly that row. After deleting such generators the one original relation can kill the final one only when its coefficient is a unit.

**Replay.** An independent winding graph checks 2,144 physical charts. It determines the full integer type, not just characteristic-specific ranks.

```js
const {model,gcd}=(()=>{
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),mod=(a,q)=>(a%q+q)%q;
function model(q,r,m,s){
 if(!(s>0 && 2*s<=r && r-2*s+1>=q && 2*m<q))throw Error("band");
 let n=(q>>1)+1,k=2*m,T=new Set,dead=new Set(),v=1;
 while(r*v%q!==1)v++;
 const orb=x=>{x=mod(x,q);return Math.min(x,q-x)};
 if(k<n){
  for(let j=m+1;j<k;j++)dead.add(j%k);
  for(let j=n-k;j<n-m-(q%2===0);j++)dead.add(j%k);
 } else{
  let A=Math.min(m+1,n),B=Math.min(m+(q%2===0?1:0),n);
  for(let j=A;j<n;j++)dead.add(j);for(let j=0;j<n-B;j++)dead.add(j);
 }
 for(let y=0;y<s;y++){let c=v*y,a=Array.from({length:k+1},(_,i)=>orb(c-m+i));if(a.slice(0,-1).every(x=>x!==a[k]))T.add(a[k]);if(a.slice(1).every(x=>x!==a[0]))T.add(a[0]);}
 for(let t of T)dead.add(k<n?t%k:t);
 let R=Array.from({length:Math.min(n,k)},(_,x)=>x).filter(x=>!dead.has(x)),g=0;
 if(k<n)for(let x of R)g=gcd(g,Math.floor((n-1-x)/k));
 return {free:R.length-+(g>0),g:g||1,T:[...T].sort((a,b)=>a-b),R};
}
return {model,gcd};
})();
function exact(q,r,m,s) {
 const n=(q>>1)+1,Q=q*r,K=m*r+s,adj=Array.from({length:n},()=>[]);
 function edge(a,b,L){adj[a].push([b,L]);adj[b].push([a,-L]);}
 let v=1;while(r*v%q!==1)v++;
 for(let y=0;y<r;y++){
  let z=Array(n).fill(1);for(let j=0;j<q;j++){
   const t=y+r*j,x=(v*y+j)%q;
   if(Math.min(t,Q-t)<K)z[Math.min(x,q-x)]=0;
  }
  const L=z.reduce((a,b)=>a+b,0);if(!L)continue;
  const a=L===n?0:z.findIndex((x,i)=>x&&!z[(i+n-1)%n]);
  if(a<0||z.filter((x,i)=>x&&!z[(i+n-1)%n]).length>1)throw Error("interval");
  edge(a,(a+L)%n,L);
 }
 let h=Array(n).fill(null),c=0,g=0;
 for(let i=0;i<n;i++)if(h[i]===null){
  c++;h[i]=0;let Q=[i];for(const a of Q)for(let [b,L] of adj[a]){
   const v=h[a]+L;
   if(h[b]===null){h[b]=v;Q.push(b);}
   else{const w=(v-h[b])/n;if(w%1)throw Error('wind');g=gcd(w,g);}
  }
 }
 return {free:c-1+(g===0),g:g||1};
}
let count=0;for(let q=10;q<=78;q+=2)for(let r=q+5;r<=q+41;r++)if(gcd(q,r)===1){
 const h=q>>2,evenHalf=q%4===0;
 for(let s=0;s<=3;s++){
  const want=[{free:0,g:h},{free:1,g:evenHalf?1:h},{free:0,g:evenHalf?h-1:h},{free:0,g:1}][s],have=exact(q,r,1,s);
  if(JSON.stringify(want)!==JSON.stringify(have))throw Error(JSON.stringify({q,r,s,want,have}));
  count++;
 }
}console.log(count);
```

This is a finite common-time CRT observation, not a continuous Lonely Runner bound.
