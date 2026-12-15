# Two and three missed labels in the seven-prime sharp-tent wheel

The [one-missed-label theorem](https://github.com/eliottcassidy2000/math/blob/7ad5fd0dbbc31c1cb1fc41ad43a5cf1553ba009c/research/gilbreath_seven_prime_hitting_set_one_defect_robustness.md) preserves the six-of-seven scale obstruction at every prime parameter q≥257. **Two misses are enough to break it in the finite wheel, but only at seven prime widths.** Three misses can never reduce the necessary count below five.

Assume gcd(s,15)=1 and that all labels exceed 29. Permit at most K marked labels to be composite. Write L={7,11,13,17,19,23,29}. For each pair a,b in L, if both are absent from the scale, the same normalized tent must survive wheel 15ab with K or fewer nonunit labels. Here are *all* pair survivals at prime q≥257 for K≤3; the minima in each row are exact.

| Pair | Exactly two misses needed | Exactly three misses needed |
|---|---|---|
| 17,29 | 307 | none |
| 19,29 | 281 | 277 |
| 23,29 | 263,269,277,281,283,293 | 257,271,307,311,313,317,337 |

All other pair wheels are blocked even with three misses. In particular any graph of permitted omissions is a subgraph of a star centered at 29. If three members of L did not divide s their three pairs would all have to survive; the star has no triangle. Thus s still has at least five factors from L under three misses, and it has at least six at all prime q≥347. With two misses, the six-factor conclusion already returns at all prime q≥311, and holds already at q=257. The usual six-factor lower bound is 7,436,429. At the listed exceptional widths, the five-factor lower bound is obtained by deleting the permitted pair with largest product. It is 323,323 wherever (23,29) is available and 437,437 at q=307 with two misses.

These five-factor bounds are attained for the **truncated wheel** consisting of 3,5 and L: choose s to be the product of the other five primes, multiply the normalized surviving labels by s modulo 15ab, and use CRT to choose a physical entrance coprime to the other five primes. At those five primes every label equals the entrance because s is divisible by them. Lift the initial normalized half-gap to any sufficiently large representative to make all gaps positive; this does not affect the wheel. Nothing here supplies prime values at the other marked labels.

## Counting shared labels only once

The tent has 2q+3 gaps; the signed increments between successive half-gaps are 0,1,…,q,…,1,0 in absolute value. The rising half starts with two equal half-gaps. For each exact bad-label count i up to K, keep the attainable pairs (v,t), where v is the last half-gap and t its ending label, all modulo 15ab. Append the two possible next heights. Appending a nonunit increases i by one. Reflect the second half and negate its labels: the final reflected state is (v,2v−t). As in the one-miss transfer, negation of the whole rising frontier lets us read this at row −v with a shift. The shared labels are t−2v and t. If e of them are nonunits, gluing exact costs i,j costs i+j−e, not i+j. At budget K every valid global path restricts to each half at cost ≤K, so no valid path was pruned. When all rising layers are empty they stay empty, giving a genuine final cutoff. For (23,29), the three-miss frontier empties at 717; the last integer width with either two or three misses is 400, which is composite.

The shared labels make a concrete difference. At q=283 **every** minimum witness has both misses on the two central labels; the replay finds a palindrome with these residues 8390 and 1615, both divisible by 5. At q=263 **every** minimum witness has both misses off the seam; one literal path fails only at zero-based offsets 334 (residue 3161, divisible by 29) and 349 (residue 3634, divisible by 23). Counting the two central labels in both halves would incorrectly exclude q=283.

The [central Pascal defect](https://github.com/eliottcassidy2000/abstract-structures/commit/e3dc8f0cd7bcb658b8d9898747f2333b6f0f113f) motivates distinguishing central and off-seam defects. The [periodic wheel defect floor](https://github.com/eliottcassidy2000/abstract-structures/commit/b4730c1e9f2f5cb702cb00c26bb0b9891ced136b) motivates tracking where a finite defect budget finally dies. The [common-phase provenance card](https://github.com/eliottcassidy2000/abstract-structures/commit/b346a4b044138b658ae2f051805e86920e0370f6) cautions against gluing independently optimized prime projections. Each pair above always uses one signed word and one shared two-label seam.

## Exact replay

The small-wheel brute force uses literal full words. The full scan checks all 21 pairs through extinction. The last section backtracks the two marked witnesses and checks their full gap and unit words independently.

```js

function defects(ps,K,B){
 const P=ps.reduce((a,b)=>a*b,1),M=(1n<<BigInt(P))-1n;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<1n)|BigInt(+ps.every(p=>t%p));
 const V=M^U, rn=Array.from({length:P},(_,v)=>(P-v)%P);
 const sh=rn.map((_,v)=>BigInt(2*v%P)),lh=sh.map(d=>BigInt(P)-d);
 const R=(x,v)=>((x<<sh[v])|(x>>lh[v]))&M;
 const S=rn.map((_,v)=>{const u=R(U,v),w=M^u;return [U&u,U^u,V&w];});
 let F=Array.from({length:K+1},()=>Array(P).fill(0n)),G=F.map(r=>r.slice()),last=Array(K+1).fill(0),results=[],gone=0;
 for(let v=0;v<P;v++){
  const a=[U,V],b=[R(U,v),R(V,v)],c=b.map(t=>R(t,v));
  for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)if(i+j+k<=K)F[i+j+k][v]|=a[i]&b[j]&c[k];
 }
 for(let h0=1;h0<=B;h0++){
  const h=h0%P;let any=false;
  for(let v=0;v<P;v++){
   let u=v+h,w=v-h;if(u>=P)u-=P;if(w<0)w+=P;let z=0n;
   for(let k=0;k<=K;k++){const t=R(F[k][u]|F[k][w],v),g=(t&U)|(z&V);G[k][v]=g;if(g)any=true;z=t;}
  }
  let best=K+1, seam=0;
  for(let v=0;v<P;v++){
   const H=G.map(r=>R(r[rn[v]],v));
   for(let i=0;i<=K;i++)if(G[i][v])for(let j=0;j<=K;j++)if(H[j]){
    const z=G[i][v]&H[j];if(!z)continue;
    for(let e=Math.min(2,i,j);e>=0;e--)if(z&S[v][e]){
     const c=i+j-e;if(c<best){best=c;seam=0;}if(c===best)seam|=1<<e;break;
    }
   }
  }
  results.push([h0,best,seam]);
  for(let k=best;k<=K;k++)last[k]=h0;
  if(!any){gone=h0;break;}[F,G]=[G,F];
 }
 return {last,gone,results};
}

function brute(ps,q,K=3){
 const P=ps.reduce((x,y)=>x*y,1),mod=x=>(x%P+P)%P;
 const steps=[0,...Array.from({length:q},(_,i)=>i+1),...Array.from({length:q},(_,i)=>q-i),0];
 const bad=t=>+ps.some(p=>t%p===0);
 let best=K+1,mask=0;
 for(let v=0;v<P;v++)for(let a=0;a<P;a++)for(let w=0;w<2**(2*q);w++){
  let u=v,t=a,k=bad(t),idx=1,b=0,i=0;
  t=mod(t+2*u);k+=bad(t);
  for(const d of steps){
   if(d)u=mod(u+((w>>i++&1)?d:-d));
   t=mod(t+2*u);idx++;
   const s=bad(t);k+=s;if(idx===q+1||idx===q+2)b+=s;if(k>best)break;
  }
  if(k<=K&&idx===2*q+3&&k<=best){if(k<best){best=k;mask=0;}mask|=1<<b;}
 }
 return [q,best,mask];
}
for(const ps of [[3],[5],[3,5],[5,7]]){
 for(const r of defects(ps,3,4).results){if(String(r)!==String(brute(ps,r[0])))throw Error("brute "+[ps,r,brute(ps,r[0])]);}
}

const E=[[7,11,91],[7,13,98],[7,17,112],[7,19,112],[7,23,112],[7,29,112],[11,13,151],[11,17,172],[11,19,168],[11,23,177],[11,29,204],[13,17,202],[13,19,232],[13,23,251],[13,29,268],[17,19,288],[17,23,374],[17,29,447],[19,23,454],[19,29,595],[23,29,717]], expectation=[[17,29,[[307,2,1]]],[19,29,[[277,3,1],[281,2,1]]],[23,29,[[257,3,1],[263,2,1],[269,2,1],[271,3,3],[277,2,1],[281,2,1],[283,2,4],[293,2,1],[307,3,1],[311,3,1],[313,3,1],[317,3,1],[337,3,1]]]];
const prime=q=>{for(let i=2;i*i<=q;i++)if(q%i===0)return false;return q>=2;};
const found=[];
for(const [a,b,B] of E){
 const z=defects([3,5,a,b],3,B);
 if(z.gone!==B)throw Error("extinction");
 const w=z.results.filter(r=>r[0]>=257&&r[1]<=3&&prime(r[0]));
 if(w.length)found.push([a,b,w]);
}
if(JSON.stringify(found)!==JSON.stringify(expectation))throw Error("prime width ledger");

function witness(q,hit){
 const P=10005,pr=[3,5,23,29],mod=x=>(x%P+P)%P,bad=x=>+pr.some(p=>x%p===0);
 const [v,t,a,b]=hit;
 function half(v,t,k){
  const no=new Set(), signs=Array(q);
  function visit(h,v,t,k){
   if(k<0)return null;
   if(h===0){const lab=[mod(t-4*v),mod(t-2*v),t];return lab.reduce((x,y)=>x+bad(y),0)===k?[v,lab]:null;}
   const key=((h*3+k)*P+v)*P+t;if(no.has(key))return null;
   const u=mod(t-2*v);
   for(const sign of [1,-1]){const z=visit(h-1,mod(v-sign*h),u,k-bad(t));if(z){signs[h-1]=sign;return z;}}
   no.add(key);return null;
  }
  const [v0,L]=visit(q,v,t,k);let x=v0;
  for(let i=1;i<=q;i++){x=mod(x+i*signs[i-1]);L.push(mod(L.at(-1)+2*x));}
  if(x!==v||L.at(-1)!==t)throw Error("reverse walk");
  return {L,v0,signs:signs.map(s=>s===1?"+":"-").join(""),rejected:no.size};
 }
 const left=half(v,t,a),right=half(v,mod(2*v-t),b);
 const L=left.L.concat(right.L.slice(0,-2).reverse().map(x=>mod(-x)));
 const bads=L.flatMap((t,i)=>bad(t)?[[i,t,pr.filter(p=>t%p===0)]]:[]);
 const h=L.slice(1).map((t,i)=>mod((t-L[i])*5003));
 const d=[0,...Array.from({length:q},(_,i)=>i+1),...Array.from({length:q},(_,i)=>q-i),0];
 if(L.length!==2*q+4 || bads.length!==2 || d.some((x,i)=>![x,mod(-x)].includes(mod(h[i+1]-h[i]))))throw Error("literal full replay");
 return {q,bads,left:{v:left.v0,t:left.L[0],signs:left.signs},right:{v:right.v0,t:right.L[0],signs:right.signs},rejected:[left.rejected,right.rejected]};
}

for(const [q,hit,bads] of [[263,[1815,9157,0,2,0],[[334,3161,[29]],[349,3634,[23]]]],[283,[1615,1615,2,2,2],[[284,8390,[5]],[285,1615,[5]]]]]){
 if(JSON.stringify(witness(q,hit).bads)!==JSON.stringify(bads))throw Error("literal witness");
}

```
