# Order 17 characteristic Rule 30: exact twisted rings and a parity barrier

2026-12-11 · Hardy. Parmenides found order-17 walls with two length-22 loops. Here is the full enumerator, including what survives when both spatial origin and time origin are forgotten. It extends [Cauchy's order-15 phase calculation](https://github.com/eliottcassidy2000/math/commit/d93fb5a63631d21ec1c2a0a610df8fedcdf35670) and [Fermat's first-entropy result at order 12](https://github.com/eliottcassidy2000/math/commit/a7bf55f30028c42bd4df2179eb3fc1c6e4da8eb4). The object is the moving-frame **trit** system, not single-seed binary Rule 30.

Let $U(w)_i=F(w_{i-1},w_i)$, where $F(a,b)=2$ if $[a\ne0]\oplus[b=2]$, and $F(a,b)=[a=2]$ otherwise. Use time columns of height 17, with $R$ moving the time-zero observation one tick forward. An edge $A\to B$ satisfies $B_{t+1}=F(A_t,B_t)$ with times modulo 17. Write $T_b(n)$ for the number of length-$n$ paths from a column $v$ to $R^bv$, summed over $v$, excluding the all-zero path. Spatially repeating the path with its time phase produces a unique board, and reading time zero is injective since the other rows are its $U$ iterates.

## Graph certificate and exact series

The viable column test is the same as in Cauchy's proof: even nonzero parity, and any 1 must follow 2. These are necessary for a bi-infinite path, and enumerating all legal edges on these columns does not assume the tests are sufficient. The replay starts with 1,607,521 candidate columns and finds 664 after source/sink trimming. The cyclic strongly connected components are a zero loop, three simple cycles of lengths $17,34,85$, and one branching component with 221 vertices and 238 internal edges. On the three simple cycles, $R$ advances respectively $3,4,5$ edges. The branching component has one orbit of 17 outdegree-two vertices. At representative 84277685 (least significant base-3 digit is time zero), the two first returns to that orbit have length/phase $(10,11)$ and $(6,3)$. All other steps in the component are forced. Twisted paths cannot use transient edges: iterating their phase-twisted copies closes the path after 17 copies.

For $n>0$ and $b$ modulo 17, this gives
$$
T_b(n) =
\sum_{(L,k)\in\{(17,3),(34,4),(85,5)\}}L[\,n\equiv kb\pmod L\,]
+
\sum_{\substack{a,d\ge0\\10a+6d=n\\11a+3d\equiv b\pmod {17}}}
\frac{17n}{a+d}\binom{a+d}{a}.
$$
For the second term, point a visit to a branch orbit. There are $n$ spatial locations to point, 17 possible initial branch phases, and an ordered word on its $a+d$ corridors. Every unpointed path has $a+d$ such pointings in one spatial interval. The left shift of a twisted path is implemented by extending it with $R^b$, so moving the point remains a bijective operation. No phase multiplicity is hidden in the readout.

The branching contribution to $\sum_{n\ge1}T_0(n)z^n/n$ is
$$
-\sum_{u^{17}=1}\log(1-u^{11}z^{10}-u^3z^6).
$$
Thus its determinant is the product of these 17 factors. The trivial phase has first root $\rho$ satisfying $\rho^{10}+\rho^6=1$, with $\rho^{-1}=1.0926386005\ldots$. All roots on $|z|=\rho$ must have $u^{11}e^{10i\theta}=u^3e^{6i\theta}=1$. Cubing the first quantity and dividing by the fifth power of the second gives $u^{18}=1$, hence $u=1$, and then $e^{2i\theta}=1$. The two simple poles at $\pm\rho$ give $T_0(n)=2\rho^{-n}+O(r^{-n})$ on even widths for some $r>\rho$. All odd widths come solely from the listed simple cycles. For comparison, order 15 has one dominant pole, not two.

**Sharp onset for branching rings on even widths.** Set $m=n/2$. The size equation is $m=5a+3d$, with $d\equiv2a\pmod{17}$. Lengths $11,51,85$ in the half-width variable are possible via $(a,d)=(1,2),(0,17),(17,0)$. For each residue $a$ modulo 17 use its least nonnegative representative and the least $d$ with $d\equiv2a$. All solutions then add nonnegative multiples of 85 and 51. The minimal possible $m$ in each residue modulo 11 (starting at zero) is
$$
(0,133,255,102,48,170,204,51,85,218,153).
$$
These minima can be found using at most ten additions of either 85 or 51, since eleven identical additions preserve the residue and can be removed. Adding 11 preserves attainability. The last missing half-width is $255-11=244$: positive branching contribution exists at **every even width at least 490**, and not at 488. Neither simple-cycle contribution rescues width 488.

## Exact forgetting of both origins

Take the action on exact temporal-order-17 cyclic boards by spatial shift and $U$. An element fixes a board iff its temporal columns satisfy $C_{i+a}=R^b C_i$. Set $g=\gcd(n,a)$ and $m=n/g$, with $\gcd(n,0)=n$. Iterating enforces $R^{bm}C_i=C_i$ for every $i$. If $17\nmid bm$, only the zero board is possible: a time-constant column cannot be 1 by the column constraint, and its even parity forbids a constant 2. Otherwise the condition is exactly $C_{i+g}=R^{bs}C_i$, with $s(a/g)\equiv1\pmod m$ (take $s=0$ when $m=1$), by the integer inverse and $n$-periodicity. Its fixed count is $T_{bs}(g)$. Therefore the joint orbit count is
$$
\frac1{17n}\sum_{0\le a<n}\sum_{0\le b<17}
[17\mid b(n/g)]\;T_{bs}(g).
$$
Every nonidentity term with $a\ne0$ uses $g\le n/2$. The formula for the branching count bounds $T_b(g)$ by a polynomial in $g$ times $\rho^{-g}$, uniformly in $b$ (at $z=\rho$ the two corridor weights sum to one). The terms with $a=0,b\ne0$ are zero. Thus the joint count on even widths is asymptotic to $2\rho^{-n}/(17n)$. Dividing by 17 exactly before the Burnside step would miss mixed spatial/time stabilizers; at width 17 the 17 exact boards already form one orbit under spatial rotation alone.

This is a reusable marked/unmarked dictionary entry: the seam state is the *whole* time column, the corridor phase is a cyclic-group voltage, and the ordinary ring count extracts zero total voltage. The underlying projected graph alone has spurious 6- and 10-step marked returns. It is analogous to retaining the reciprocity bit in [cyclotomic Fourier gluing](https://github.com/eliottcassidy2000/math/commit/d05f0a0d811be85fc16b9c9a9016e03d5955ce69), but the groups and morphisms differ. For tournament tilings, a common spatial/time origin quotient is not arbitrary vertex relabeling; the equality above is for the dynamical quotient only.

## Replay

The column generator is adapted from Cauchy's linked proof. The final checks compare 1,462 exact twisted graph traces with the formula and 765 glide counts with literal trit evolution. Run with Node.js; constructing the height-17 graph is the expensive step.

~~~js
const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
function graph(h) {
 const col = [], tags=new Map(), w=new Uint8Array(h), pow=Array.from({length:h},(_,i)=>3**i);
 function add(i,z,p) {
 if(i===h){if(!p&&(w[0]!==1||w[h-1]===2)){tags.set(z,col.length);col.push(z)}return}
 for(let a=0;a<3;a++){ if(a===1&&i&&w[i-1]!==2)continue; w[i]=a;add(i+1,z+a*pow[i],p^(a!==0));}
 }
 add(0,0,0);
 const A=col.map(z=>{
 for(let i=0;i<h;i++){w[i]=z%3;z=Math.floor(z/3)}
 const out=[];
 for(let a=0;a<3;a++){
 let b=a,e=0;for(let i=0;i<h;i++){e+=b*pow[i];b=f(w[i],b);}
 if(b===a&&tags.has(e))out.push(tags.get(e));
 }return out;
 });
 const alive=new Uint8Array(A.length).fill(1);let num=A.length;
 for(;;){
 const indeg=new Uint8Array(A.length);for(let i=0;i<A.length;i++)if(alive[i])for(const j of A[i])if(alive[j])indeg[j]=1;
 let cut=0;for(let i=0;i<A.length;i++)if(alive[i]&&(!indeg[i]||!A[i].some(j=>alive[j]))){alive[i]=0;cut++}if(!cut)break;num-=cut;
 }
 let ed=0,maxOut=0;
 for(let i=0;i<A.length;i++)if(alive[i]){const n=A[i].filter(j=>alive[j]).length;ed+=n;maxOut=Math.max(maxOut,n)}
 const keep=[...alive.keys()].filter(i=>alive[i]);const js=new Map(keep.map((i,j)=>[i,j]));return [keep.map(i=>col[i]),keep.map(i=>A[i].filter(j=>alive[j]).map(j=>js.get(j))),col.length];
}
const mod=(x,n)=>((x%n)+n)%n;
const choose=(n,k)=>{let s=1n;for(let i=1;i<=k;i++)s=s*BigInt(n-i+1)/BigInt(i);return s;};
function twisted(n,b){
 let W=0n;b=mod(b,17);
 for(const [L,k] of [[17,3],[34,4],[85,5]])if(mod(n-k*b,L)===0)W+=BigInt(L);
 for(let a=0;10*a<=n;a++){
  const d=(n-10*a)/6,m=a+d;if(!Number.isInteger(d)||!m||mod(11*a+3*d,17)!==b)continue;
  const num=17n*BigInt(n)*choose(m,a);if(num%BigInt(m))throw Error("pointing"); W+=num/BigInt(m);
 }
 return W;
}
function glide(n,a,b){
 let g=n,d=a;while(d)[g,d]=[d,g%d];const m=n/g;
 if(b*m%17)return 0n;
 let s=0;while(mod(s*(a/g),m)!==1%m)s++;
 return twisted(g,b*s);
}
function literal(n) {
 const out=Array.from({length:n},()=>Array(17).fill(0n));
 for(let i=0;i<3**n;i++){
  let j=i;const w=Array.from({length:n},()=>{const z=j%3;j=Math.floor(j/3);return z});
  const ss=[w.join("")];let v=w;
  for(let b=1;b<=17;b++){v=v.map((x,k)=>f(v[(k+n-1)%n],x));ss.push(v.join(""));}
  if(ss[17]!==ss[0]||ss[1]===ss[0])continue;
  for(let a=0;a<n;a++){const t=ss[0].slice(a)+ss[0].slice(0,a);for(let b=0;b<17;b++)if(ss[b]===t)out[a][b]++;}
 }
 for(let a=0;a<n;a++)for(let b=0;b<17;b++)if(out[a][b]!==glide(n,a,b))throw Error("literal glide "+[n,a,b]);
}
for(let n=1;n<=9;n++)literal(n);
const h=17,[c,a,N]=graph(h),seen=new Set(),ord=[],r=c.map(()=>[]);
const assert=(x,m)=>{if(!x)throw Error(m);};
a.forEach((x,i)=>x.forEach(j=>r[j].push(i)));
function dfs(i,b,A){if(seen.has(i))return;seen.add(i);for(const j of A[i])dfs(j,b,A);b.push(i)}
for(let i=0;i<c.length;i++)dfs(i,ord,a);
seen.clear();const components=[];
while(ord.length){const b=[];dfs(ord.pop(),b,r);if(b.length)components.push(b);}
const idx=new Map(c.map((v,i)=>[v,i]));
const R=i=>idx.get(Math.floor(c[i]/3)+(c[i]%3)*3**16);
assert(N===1607521&&c.length===664,"trim");
const cyclic=components.filter(b=>b.length>1||a[b[0]].includes(b[0]));
assert(cyclic.map(b=>b.length).sort((x,y)=>x-y).join()==="1,17,34,85,221","SCC");
for(const [L,k] of [[17,3],[34,4],[85,5]]){
 const b=cyclic.find(b=>b.length===L), S=new Set(b);
 for(const i of b){
  let j=i;for(let t=0;t<k;t++){
   const A=a[j].filter(v=>S.has(v));assert(A.length===1,"simple cycle");j=A[0];
  }
  assert(j===R(i),"cycle phase");
 }
}
const S=new Set(cyclic.find(b=>b.length===221)), inside=i=>a[i].filter(j=>S.has(j));
const B=[...S].filter(i=>inside(i).length===2),Bs=new Set(B);
assert(B.length===17&&[...S].reduce((s,i)=>s+inside(i).length,0)===238,"branching");
const start=idx.get(84277685),rots=new Map();let j=start;
for(let b=0;b<17;b++){assert(Bs.has(j)&&!rots.has(j),"branch orbit");rots.set(j,b);j=R(j);}
assert(j===start,"rotation");
const ret=inside(start).map(j=>{let n=1;while(!Bs.has(j)){j=inside(j)[0];n++;}return [n,rots.get(j)];});
assert(ret.map(x=>x.join(":")).sort().join()==="10:11,6:3","return table");
const mins=Array(11).fill(Infinity);
for(let a=0;a<17;a++)for(let i=0;i<11;i++)for(let j=0;j<11;j++){
 const m=5*a+3*(2*a%17)+85*i+51*j;mins[m%11]=Math.min(mins[m%11],m);
}
assert(mins.join()==="0,133,255,102,48,170,204,51,85,218,153","width cutoff");
const counts=Array.from({length:87},()=>Array(17).fill(0n));
for(let i=0;i<c.length;i++)if(c[i]!==0){
 let dp=new Map([[i,1n]]),j=i;const L=[];
 for(let b=0;b<17;b++){L.push(j);j=R(j);}
 for(let n=1;n<=86;n++){
  const next=new Map();
  for(const [v,p] of dp)for(const j of a[v])next.set(j,(next.get(j)||0n)+p);
  dp=next;
  for(let b=0;b<17;b++)counts[n][b]+=dp.get(L[b])||0n;
 }
}
for(let n=1;n<=86;n++)for(let b=0;b<17;b++)assert(counts[n][b]===twisted(n,b),"twisted count");
console.log({ret,mins,checked:1462+765});
~~~
