# Four independent Hoffman–Singleton hexagon directions span a primitive lattice

This extends [Shannon's rank-two theorem](https://github.com/eliottcassidy2000/math/commit/c59bbdf2159d988e099b40d3be0334db3fbbe048): **every rationally independent bank of at most four physical hexagon label vectors is primitive**. Consequently every nonnegative rational triangle filling of integral chart margins on a cactus of hexagons whose label rank is at most four has an integral nonnegative filling on the same support. The proof uses the same independent interval variables on the cactus cycles. It does not assert this for rank five or for arbitrary supports.

## Constant weight and the primes that can matter

Each nonzero vector has six entries of magnitude one. On its six-label support its signs are determined up to global sign by Shannon's exact census. The new incidence audit shows that no distinct supports share four labels: listing the 15 four-subsets of each support gives no repeated key. Under the physical automorphisms from [the square-root calculation](https://github.com/eliottcassidy2000/math/blob/bd049c8038349304d01b8e114a40b352ee1e1162/05-knowledge/results/heraclitus_hoffman_singleton_square_roots_polarity_obstruction_20261212.md), the 84,000 supports form two orbits of sizes 63,000 and 21,000. Rational and modular rank are invariant under their action and under changing column signs.

For three independent columns, any modular relation has all three coefficients nonzero by the rank-two theorem. At 2 it is exactly an XOR triple, and the audit below finds that all such triples are rationally dependent. For every odd prime, each used label must occur at least twice. On a fixed column let \(a,b\) count labels occurring exactly twice or three times. The pair-overlap bound gives \(a+2b\le6\), while \(a+b=6\); hence \(b=0\). The twice-incidence rows force all three coefficients to agree up to sign, so the modular relation is already rational.

For four independent columns, any modular dependence uses all four. Write \(a,b,c\) for a column's labels of occupancy two, three, four. Then \(a+b+c=6\), \(a+2b+3c\le9\), so \(a\ge3\). The graph linking two columns when a label occurs in exactly those two must be connected. If disconnected it has two components of two columns each since no vertex is isolated. Every column would then have precisely three labels of occupancy two with its partner, leaving three labels of occupancy three and no occupancy four. But every triple of columns includes a partner pair, already at its intersection cap of three. Contradiction. The connected two-incidence graph forces any modular dependence to have coefficients all equal up to sign. For \(p\ge5\), the sum on each row has absolute value at most four, so a modular dependence would already be rational.

Thus only **2 and 3** require a rank-four audit. No bound on the magnitudes of four-column determinants is needed.

## Complete small-prime audit

In a full-support modular relation every column's six labels occur at least twice among the four columns. Therefore the first column meets one of the other three in at least two labels. By the intersection cap the chosen pair meets in two or three labels. Use one fixed representative per first-column orbit and test all possible second columns with this overlap. At 2 the support of their sum has size six or eight. At 3, compute their signed sum for both relative signs, whose support has size at least six. If a second pair supplies this sum, at least one of its columns covers at least half its support. Candidate third columns are therefore found by a three-subset lookup for support size six, and a four-subset lookup for larger support. The last column is forced by XOR or signed reduction mod 3. Rank is then checked exactly over the rationals, by the displayed integer elimination. Every reconstructed relation is rationally dependent, at both primes.

| first orbit size | XOR triple partners | reconstructed ordered quadruples mod 2 | mod 3 | rational rank four |
|---:|---:|---:|---:|---:|
| 63,000 | 70 | 13,586 | 13,586 | 0 |
| 21,000 | 76 | 14,318 | 14,318 | 0 |

These are ordered audit counts with fixed first representatives, not counts of distinct physical supports. Excluding all primes proves primitivity, via Smith form. The cactus box-slice argument then applies up to rank four without changing the positivity constraints.

## Replay

Take Shannon's source through the completion of the hexagon census (before the declaration of hist), then append:

```js

const d=[...G].map(([x,v])=>[String(x),v.map(e=>({path:e.path,labels:e.labels,d:[...e.d]}))]);
const data={E},dat=d;
const small=(()=>{const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const {E}=data;
const lk=new Map(E.map(([i,j],a)=>[i*50+j,a]));
const perms=encoded.map(s=>s.match(/../g).map(x=>parseInt(x,36))).map(g=>E.map(([i,j])=>{const a=g[i],b=g[j];return lk.get(Math.min(a,b)*50+Math.max(a,b));}));
const B=d.map(([k,v])=>({k:BigInt(k),v,s:v[0].labels,p:v[0].d.reduce((s,[i,d])=>d===1?s|1n<<BigInt(i):s,0n),m:v[0].d.reduce((s,[i,d])=>d===-1?s|1n<<BigInt(i):s,0n)}));
const ix=new Map(B.map(b=>[b.k,b]));
const seen=new Set(), reps=[];
for(const a of B)if(!seen.has(a.k)){
 const t=[a];seen.add(a.k);
 for(const b of t)for(const p of perms){
  const k=b.s.reduce((s,j)=>s|(1n<<BigInt(p[j])),0n); if(!ix.has(k))throw Error("bad orbit");
  if(!seen.has(k)){seen.add(k);t.push(ix.get(k));}
 }
 reps.push([a,t.length]);
}
const pc=x=>{let n=0;while(x){n++;x&=x-1n;}return n;};
const flags=[],hit=[];
for(const [a,len] of reps){let c2=0,c3=0,ind2=0,ind3=0,dis2=0,dis3=0,forced2=0,fn=null;
for(const b of B){
 const k=pc(a.k&b.k);
 if(k===3){
  const c=ix.get(a.k^b.k);if(c){
   c2++;
   const dependent=[1,-1].some(e=>[1,-1].some(f=>{
    const ds=new Map();for(const [i,v] of a.v[0].d)ds.set(i,v);for(const [i,v] of b.v[0].d)ds.set(i,(ds.get(i)||0)+e*v);for(const [i,v] of c.v[0].d)ds.set(i,(ds.get(i)||0)+f*v);
    return [...ds.values()].every(x=>!x);
   }));
   if(!dependent){ind2++;for(const x of a.v)for(const y of b.v)for(const z of c.v)if(new Set([...x.path,...y.path,...z.path]).size===18){dis2++;fn??=[x,y,z];}}
  }
 }
 if(k===4||k===5)for(const [p,m] of [[b.p,b.m],[b.m,b.p]]){
  const ac=a.p|a.m,bc=p|m;const P=(a.p&~bc)|(p&~ac)|(a.m&m),M=(a.m&~bc)|(m&~ac)|(a.p&p);
  const c=ix.get(P|M);if(c&&(c.p===P&&c.m===M||c.p===M&&c.m===P)){
   c3++;ind3++;for(const x of a.v)for(const y of b.v)for(const z of c.v)if(new Set([...x.path,...y.path,...z.path]).size===18)dis3++;
  }
 }
}
flags.push([len,c2,ind2,dis2,c3,ind3,dis3]);hit.push(fn);}
return {flags,hit,reps:reps.map(([a,len])=>[a.v[0],len])};
})();
const two=(()=>{
const B=d.map(([k,v])=>({k:BigInt(k),v,s:v[0].labels.slice().sort((a,b)=>a-b)})),ix=new Map(B.map(a=>[a.k,a]));
const tr=new Map(),qu=new Map();
for(const a of B){
 const s=a.s;
 for(let i=0;i<4;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<6;k++){
  const t=(s[i]*175+s[j])*175+s[k];const l=tr.get(t);if(l)l.push(a);else tr.set(t,[a]);
  for(let h=k+1;h<6;h++){const key=t*175+s[h];if(qu.has(key))throw Error("nonlinear 4-key");qu.set(key,a);}
 }
}
function rank(a){
 const r=[...new Set(a.flatMap(a=>a.s))].map(j=>a.map(a=>a.v[0].d.find(t=>t[0]===j)?.[1]||0));let k=0;
 for(let j=0;j<4;j++){const i=r.findIndex((x,l)=>l>=k&&x[j]);if(i<0)continue;[r[k],r[i]]=[r[i],r[k]];for(let l=k+1;l<r.length;l++){const u=r[l][j],v=r[k][j];if(u)for(let t=j;t<4;t++)r[l][t]=r[l][t]*v-u*r[k][t];}k++;}
 return k;
}
const p=Array.from({length:175},(_,i)=>1n<<BigInt(i)), n=[];
let first=null;
for(const a of [B[0],B.find(x=>x.v[0].labels.join()==="174,39,172,161,90,3")]){
 let tested=0,deps=0;
 for(const b of B){const I=a.s.filter(i=>b.k&p[i]).length;if(I!==2&&I!==3)continue;
  const X=a.k^b.k, A=[...a.s,...b.s].filter(i=>X&p[i]).sort((a,b)=>a-b),cand=new Set();
  for(let i=0;i<A.length-2;i++)for(let j=i+1;j<A.length-1;j++)for(let k=j+1;k<A.length;k++){
   const t=(A[i]*175+A[j])*175+A[k];if(I===3){for(const u of tr.get(t)||[])cand.add(u);}
   else for(let h=k+1;h<A.length;h++){const o=qu.get(t*175+A[h]);if(o)cand.add(o);}
  }
  for(const c of cand){if(c===a||c===b)continue;const d=ix.get(X^c.k);if(!d||d===a||d===b)continue;tested++;
   if(rank([a,b,c,d])!==4)continue;deps++;
   for(const aa of a.v)for(const bb of b.v)for(const cc of c.v)for(const dd of d.v)if(new Set([...aa.path,...bb.path,...cc.path,...dd.path]).size===24)return {w:[aa,bb,cc,dd],tested,deps,I};
   first??=[a.v[0],b.v[0],c.v[0],d.v[0]];
  }
 }
 n.push([tested,deps]);
}
return {n,first};})();
const three=(()=>{
const B=d.map(([k,v])=>({k:BigInt(k),v,s:v[0].labels.slice().sort((a,b)=>a-b),p:v[0].d.reduce((s,[i,d])=>d===1?s|1n<<BigInt(i):s,0n),m:v[0].d.reduce((s,[i,d])=>d===-1?s|1n<<BigInt(i):s,0n)})),ix=new Map(B.map(a=>[a.k,a]));
const tr=new Map(),qu=new Map();
for(const a of B){
 const s=a.s;
 for(let i=0;i<4;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<6;k++){
  const t=(s[i]*175+s[j])*175+s[k];const l=tr.get(t);if(l)l.push(a);else tr.set(t,[a]);
  for(let h=k+1;h<6;h++){const key=t*175+s[h];if(qu.has(key))throw Error("nonlinear 4-key");qu.set(key,a);}
 }
}
function rank(a){
 const r=[...new Set(a.flatMap(a=>a.s))].map(j=>a.map(a=>a.v[0].d.find(t=>t[0]===j)?.[1]||0));let k=0;
 for(let j=0;j<4;j++){const i=r.findIndex((x,l)=>l>=k&&x[j]);if(i<0)continue;[r[k],r[i]]=[r[i],r[k]];for(let l=k+1;l<r.length;l++){const u=r[l][j],v=r[k][j];if(u)for(let t=j;t<4;t++)r[l][t]=r[l][t]*v-u*r[k][t];}k++;}
 return k;
}

const p=Array.from({length:175},(_,i)=>1n<<BigInt(i)), n=[];
function sum(p,m,q,n){
 const ac=p|m,bc=q|n;
 return [(p&~bc)|(q&~ac)|(m&n),(m&~bc)|(n&~ac)|(p&q)];
}
for(const a of [B[0],B.find(x=>x.v[0].labels.join()==="174,39,172,161,90,3")]){
 let tested=0,deps=0;
 for(const b of B){const I=a.s.filter(i=>b.k&p[i]).length;if(I!==2&&I!==3)continue;
 for(const [bp,bm] of [[b.p,b.m],[b.m,b.p]]){
  const [P,M]=sum(a.p,a.m,bp,bm);const X=P|M,A=[...new Set([...a.s,...b.s])].filter(i=>X&p[i]).sort((a,b)=>a-b),cand=new Set();
  for(let i=0;i<A.length-2;i++)for(let j=i+1;j<A.length-1;j++)for(let k=j+1;k<A.length;k++){
   const t=(A[i]*175+A[j])*175+A[k];
   if(A.length<=6){for(const u of tr.get(t)||[])cand.add(u);}
   else for(let h=k+1;h<A.length;h++){const o=qu.get(t*175+A[h]);if(o)cand.add(o);}
  }
  for(const c of cand){if(c===a||c===b)continue;for(const [cm,cp] of [[c.p,c.m],[c.m,c.p]]){
   const [D,E]=sum(P,M,cp,cm),d=ix.get(D|E);if(!d||d===a||d===b||d===c||!(d.p===D&&d.m===E||d.p===E&&d.m===D))continue;
   tested++;
   if(rank([a,b,c,d])!==4)continue;deps++;
   return {w:[a,b,c,d].map(x=>x.v[0]),tested,deps,I};
  }}
 }}
 n.push([tested,deps]);
}
return {n};})();
if(JSON.stringify(small.flags)!=="[[63000,70,0,0,0,0,0],[21000,76,0,0,0,0,0]]"
||JSON.stringify(two.n)!=="[[13586,0],[14318,0]]"
||JSON.stringify(three.n)!=="[[13586,0],[14318,0]]")throw Error("hexagon span census");

```
