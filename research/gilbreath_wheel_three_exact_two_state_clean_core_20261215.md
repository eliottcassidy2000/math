# Wheel 3 has an exact two-state seam, not an additive reset

The [weighted wheel collar calculation](https://github.com/eliottcassidy2000/each-problem/blob/986eaeafc2fa54fc5cdd091bce55b920234df6b8/gilbreath/wheel-weighted-endpoint-collars-sharp-all-lengths.md) finds that wheel 3 does not settle into additive entrance and exit charges. The [named seam dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/334667a4129076e198ceaa2043a9a281e0f4e5f0/abstract-concepts/finite-transfer-cost-separability-and-seam-matching.md) suggests retaining the two viable seam states rather than asking for additivity.

Use states (phase, gap, label), with a charge of one for each zero arrival label and none for the initial label. The only directed zero-cost cycle, up to rotation, is
```
(0,0,1) → (1,1,2) → (2,0,2) → (0,0,2) → (1,2,1) → (2,0,1) → (0,0,1).
```
For **every length n≥15**, take a seven-step entrance collar and an eight-step exit collar. Restrict their intermediate endpoints to this cycle and follow the cycle at zero cost for exactly n−15 steps. The minimum of the two resulting sums equals the unrestricted optimum for **all** initial phases and endpoints, including zero labels. The middle holds one bit: three steps interchange its two states, six act identically.

**Sharpness.** For each n≥14 the minimum possible sum of fixed collar lengths for this specified core is 14 for n≡0 or 2 mod 3, and 15 for n≡1 mod 3. The minimizing pairs are respectively (7,7) and (7,8) or (8,7). For 1≤n≤13 there is no such factorization. Thus total length 15 is sharp for a uniform choice. The two channels cannot generally be collapsed to one: at phase zero and n=15, from gap-zero inputs with labels (1,2) to gap-zero outputs with the same labels, the charge matrix is ((2,0),(0,2)), whose mixed difference is 4. The maximum charge over all endpoints in the stable range is four.

## Finite verification and infinite propagation

The replay finds the zero-cost cycle without guessing it, computes the unrestricted weighted matrices and the core-restricted collar composition, then checks lengths 14–19 plus the full six-step period condition. For each initial phase, equality of weighted matrices at two lengths six apart propagates forward because their outgoing one-step phase agrees. In the collar test, the middle core transition also depends only on the length modulo six, so the same finite band proves sharpness forever; candidates of combined length greater than 15 cannot improve the bound.

```js
const mod=x=>(x%3+3)%3,N=27,I=100;
const phase=x=>x/9|0;
const G=Array.from({length:N},(_,i)=>{
 const h=mod(phase(i)+1),g=(i%9/3)|0,a=i%3;
 return [...new Set([-1,1].map(s=>mod(g+s*h)))].map(b=>9*h+3*b+mod(a+b));
});
const Z=G.map(v=>v.filter(j=>j%3));
const C=[1,14,20,2,16,19];
const cycles=new Set();
function cyc(s,v,path){
 for(const w of Z[v])if(w===s)cycles.add(path.join());
 else if(!path.includes(w)&&w>s)cyc(s,w,[...path,w]);
}
for(let s=0;s<N;s++)cyc(s,s,[s]);
if(cycles.size!==1||!cycles.has(C.join()))throw Error("core");
const W=Array.from({length:3},(_,h)=>{
 const mats=[Array.from({length:9},(_,i)=>Array.from({length:9},(_,j)=>i===j?0:I))];
 for(let n=1;n<=20;n++){
  const A=mats.at(-1),B=Array.from({length:9},()=>Array(9).fill(I));
  for(let u=0;u<9;u++)for(const v of G[9*mod(h+n-1)+u])
   for(let a=0;a<9;a++)B[a][v%9]=Math.min(B[a][v%9],A[a][u]+ +(v%3===0));
  mats.push(B);
 }
 return mats;
});
function exact(n,L,R){
 for(let h=0;h<3;h++){
  const g=mod(h+L),j=mod(h+n-R), core=C.map((x,i)=>phase(x)===g?i:-1).filter(i=>i>=0);
  for(let a=0;a<9;a++)for(let b=0;b<9;b++){
   const cost=Math.min(...core.map(i=>W[h][L][a][C[i]%9]+W[j][R][C[(i+n-L-R)%6]%9][b]));
   if(cost!==W[h][n][a][b])return false;
  }
 }
 return true;
}
for(let h=0;h<3;h++)if(String(W[h][14])!==String(W[h][20]))throw Error("period");
for(let n=1;n<=20;n++){
 let best=Infinity, pairs=[];
 for(let L=0;L<=Math.min(n,15);L++)for(let R=0;R<=Math.min(n-L,15-L);R++)if(exact(n,L,R)){
  if(L+R<best){best=L+R;pairs=[]} if(L+R===best)pairs.push([L,R]);
 }
 const target=n<14?[]:n%3===1?[[7,8],[8,7]]:[[7,7]];
 if(String(pairs)!==String(target)||(n>=15&&!exact(n,7,8)))throw Error("sharp collars "+n);
}
if(Math.max(...W.flatMap(t=>t.slice(15,21).flat(2)))!==4)throw Error("charge");
```

This identifies the exact obstruction to separability in a modular reset model. It does not produce consecutive primes or prove Gilbreath.
