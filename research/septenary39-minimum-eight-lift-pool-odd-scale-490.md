# Odd scales first fit on 490 rows among pools of the minimum Fano lifts

The 12 [minimum-scale invariant lifts of 8D](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) are positive multisets. Among **unions of their supports**, precisely four smallest pools admit an unscaled **signed** integral lift of D. Each has **490 distinct permutations**, and each is the union of just two of the 12 supports. These same four pools admit nonnegative integer lifts at every sufficiently large scale, so 490 is also the exact minimum pool size for **any odd positive scale**. The lower bound is only over such unions; it is not a search over arbitrary supports of size below 490.

This reduces the previously exhibited [980-row cofinite support](https://github.com/eliottcassidy2000/math/blob/9a46cb18fd61f8d29a7668fefe4239618e93bd23/research/septenary39-unrestricted-scales-cofinite-positive-support.md) by half. A shallower binary test gives a false candidate: two 392-row pools carry a mod-2 solution but fail already modulo 4. The 490-row certificates do not decide scale one with nonnegative weights or the smallest odd positive scale.

## Exact order-seven reduction

Each pool is a union of full Fano orbits and contains a positive lift of 8D. If it contains any signed lift of D, take its group sum under a fixed Singer cycle of order seven. That gives an orbit-constant signed lift of 7D. Subtract it from one invariant lift of 8D to obtain an orbit-constant signed lift of D on the **same support**. Conversely an orbit-constant signed lift is a signed lift. Thus the order-seven quotient is exact for this signed existence test, even though it cannot certify unscaled *nonnegative* existence.

Keep one of the 175 triple-cell orbits as a row index, or equivalently one representative cell per orbit. The columns are sums over Singer permutation orbits, of size 1 or 7. Restrict these invariant columns to the marked representative cells. Each column has Euclidean norm at most 7√35<42, since a single transport column has 35 unit entries. Every nonzero minor is therefore smaller in absolute value than 42^175<2^1024. By the integer Smith form, no nonzero invariant factor can have 2-adic valuation at least 1024. Since 8D already belongs to the supported column lattice, the class of D in its integer quotient has order dividing eight. It is zero exactly when the reduced system is soluble modulo 2^1024: this tests the entire 2-primary part, and all odd components and the free component already vanish.

The implementation first tries modulo 256 to reject cheaply. Unit-pivot elimination uses row swaps and invertible column operations over the current ring; if the leftover matrix is even, a left-over odd target coordinate is impossible. Otherwise divide the whole residual matrix and target by two and decrease the modulus. Only a pool surviving the cheap test is checked at the proved 1024-bit cutoff. Among the 469 distinct nonempty unions, 47 have at most 490 rows. Exactly four of those pass. The residual Smith pivot distributions in the four passing quotients have ranks 63,63,60,60, each with largest 2-valuation one.

## From signed scale one to all sufficiently large scales

If any odd scale k has a nonnegative lift then Bézout with the existing scale-eight lift gives a signed scale-one lift, so all smaller failed pools are ruled out for *every* odd scale. Conversely, sum the positive scale-eight lifts of the constituent supports. The sum is strictly positive at each row in the pool. Adding enough copies of this positive sum to any fixed bounded multiple of a signed scale-one lift clears all negative multiplicities. Taking representatives modulo the scale of the positive sum proves cofiniteness. For the four minimal pools the positive sum comes from two lifts, so that scale is 16.

## Replay

Use the [minimum-lift support replay](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) through its `lift carrier` assertion, before its unrestricted nonnegative rounding search. Bit masks in the output label subsets of its 12 lifts, not permutation rows.

```js

const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0)),gi=V.map(x=>g.indexOf(x)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const move=Q=>gi.map(x=>gt[Q[x-1]-1]); const lookup=new Map(perms.map((P,i)=>[P.join(""),i]));
const lab=new Int16Array(1225).fill(-1), reps7=[];
for(let i=0;i<1225;i++)if(lab[i]<0){
 let s=0,j=i;do{lab[j]=reps7.length;s++;j=35*ID.get(idx(T[Math.floor(j/35)].map(x=>g[x-1])))+ID.get(idx(T[j%35].map(x=>gt[x-1])));}while(j!==i);
 if(s!==7)throw Error("cell orbit");reps7.push(i);
}
const rowIx=new Int16Array(1225).fill(-1);reps7.forEach((x,i)=>rowIx[x]=i);
const d7=reps7.map(i=>desired[i]),X7=[], orbit7=new Int16Array(perms.length).fill(-1);
for(let i=0;i<perms.length;i++)if(orbit7[i]<0){
 let v=i,n=0;const a=new Uint8Array(175);
 do{orbit7[v]=X7.length;n++;for(const j of cells(perms[v]))if(rowIx[j]>=0)a[rowIx[j]]++;v=lookup.get(move(perms[v]).join(""));}while(v!==i);
 X7.push([n,a]);
}
const R=out.solutions.map(S=>S.flatMap(([i])=>[...new Set(GA.map(g=>orbit7[lookup.get(act([...keys[i]].map(Number),g).join(""))]))]));
function gauss(U,bits){
 let q=1n<<BigInt(bits),mask=q-1n;
 const H=U.map(i=>Array.from(X7[i][1],BigInt));H.push(d7.map(BigInt));
 const R=H[H.length-1], val=[];
 const inv=(x,mask,b)=>{let u=1n;for(let k=1;k<b;k*=2)u=(u*(2n-x*u))&mask;return u;};
 let j0=0,depth=0;
 for(let i0=0;i0<175&&j0<H.length-1&&q>1n;){
  let i=-1,j=-1;
  outer:for(let s=j0;s<H.length-1;s++)for(let r=i0;r<175;r++)if(H[s][r]&1n){i=r;j=s;break outer;}
  if(i<0){
   if(R.slice(i0).some(x=>x&1n))return {ok:false,at:depth+1,val};
   for(let s=j0;s<H.length;s++)for(let r=i0;r<175;r++)H[s][r]>>=1n;
   q>>=1n;mask=q-1n;depth++;continue;
  }
  for(let s=j0;s<H.length;s++)[H[s][i],H[s][i0]]=[H[s][i0],H[s][i]];
  [H[j0],H[j]]=[H[j],H[j0]];
  const b=H[j0],u=inv(b[i0],mask,bits-depth);
  for(let r=i0;r<175;r++)b[r]=(b[r]*u)&mask;
  for(let s=j0+1;s<H.length;s++)if(H[s][i0]){
   const t=H[s][i0];
   for(let r=i0;r<175;r++)H[s][r]=(H[s][r]-t*b[r])&mask;
  }
  val.push(depth);i0++;j0++;
 }
 return {ok:q===1n||R.slice(j0).every(x=>x===0n),val};
}
const unions=new Map;
for(let mask=1;mask<1<<R.length;mask++){const S=new Set;for(let j=0;j<R.length;j++)if(mask&(1<<j))for(const x of R[j])S.add(x);const U=[...S].sort((a,b)=>a-b),sig=U.join();if(!unions.has(sig))unions.set(sig,{mask,U,n:U.reduce((n,i)=>n+X7[i][0],0)});}
const L=[...unions.values()].sort((a,b)=>a.n-b.n);
let tested=0,best=[];
for(const a of L){if(best.length&&a.n>best[0].n)break;tested++;const r=gauss(a.U,8);if(r.ok){const deep=gauss(a.U,1024);if(deep.ok)best.push({...a,rank:deep.val.length,e:Math.max(...deep.val)});}}
if(X7.length!==726||L.length!==469||tested!==47||
 best.map(x=>[x.mask,x.n,x.rank,x.e].join(":")).join(",")!=="17:490:63:1,34:490:63:1,80:490:60:1,96:490:60:1")throw Error("odd-lift minimum");
const thin=L.filter(x=>x.n===392).map(a=>[a.mask,gauss(a.U,8).at]);
if(JSON.stringify(thin)!=="[[260,2],[520,2],[2064,1],[2080,1]]")throw Error("392-row obstruction");
```
