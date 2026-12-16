# Exact nonic replay with 9,406 reserved positions and 2,058 repair toggles

Combine the [minimum-support quartic and quintic units](https://github.com/eliottcassidy2000/math/blob/fec32a19f25e5a1eeec43e0ae300893bb7826f7f/research/gilbreath-optimal-quintic-sextic-septic-unit-nonic-reserve.md) with [bitwise reserve placement from the octic](https://github.com/eliottcassidy2000/math/blob/b34c6ff7095efed6078baddbbcd5cd9a5fc8761d/research/heraclitus_gilbreath_octic_binary_digit_reserve_3096.md). On the same shape (1,16384), first hole 387072, phase 32/64 and seed 0, the original nonic polynomial check still passes and the final selection is still 196,607 reversals.

- Original reserved-digit chart: 33,750 positions reserved, 6,452 repair toggles.
- Prior chart with both compact units: 23,062 reserved, 5,404 toggles. The prior quintic-only chart used 24,022 reserved positions and 4,876 toggles.
- Bitwise chart with both units: **9,406 reserved, 2,058 toggles**. The quintic residual is −454,693,379,798,909,568,155, odd, so the new unit bank is used.

The quintic high bank starts at bit 10: five distinct powers of two have minimum exponent sum 0+1+2+3+4=10. Below that, retain the two balanced base-32 places supplied by the literal unit and its dilation. The allowed bit ranges are checked against physical span, and in this replay the exact refit pins only slabs 5 and 6 at 1%. The counts are a construction, not minima or a new onset.

## Exact substitutions

Apply these to the [original nonic replay](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2ff9fc7783aa925ab4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md). First insert immediately before the loop checking the jets of G:

```js
const sym=(adds,drops)=>[...adds.flatMap(v=>[[-v,1],[v,1]]),...drops.flatMap(v=>[[-v,-1],[v,-1]])];
const AA=sym([36,60,90,120],[43,67,77,123]);
const slid=(p,d,s=1)=>p.map(([j,e])=>[j+d,e*s]);
G[4]=slid(AA,123).map(([j,e])=>[BigInt(j),e]);
G[5]=[...slid(AA,124),...slid(AA,123,-1)].map(([j,e])=>[BigInt(j),e]);
for(const k of [4,5])if(new Set(G[k].map(([j])=>j)).size!==2**k)throw Error("unit collision");
```

In `close`, replace the two nested reserve loops after `ker` and before `let C=Array` by:

```js
 const cutoff=[0,0,2,3,8,10];
 const levels=k=>[
   ...Array.from({length:cutoff[k]/k},(_,i)=>[i*k,k]),
   ...Array.from({length:caps[k-1]-cutoff[k]+1},(_,i)=>[i+cutoff[k],1])
 ];
 for(let k=5;k>=1;k--)for(let [d,bits] of levels(k).reverse()){
   const f=2**d;
   const st=k===1?ker([f]):bits===1?(()=>{
     const n=d-k*(k-1)/2, a=Math.floor(n/k), r=n%k;
     if(a<0)throw Error("underdetermined dilation");
     return ker(Array.from({length:k},(_,i)=>2**(a+i+(i>=k-r?1:0))));
   })():G[k].map(([a,s])=>[2**(d/k)*Number(a),s]);
   if(st.reduce((s,[j,e])=>s+BigInt(e)*ch(j,k),0n)!==BigInt(f))throw Error("delta");
   const A=Math.max(...st.map(a=>a[0])),num=1<<(bits-1);
   if(A>=b)return {bad:"span",k,d,A};
   for(let sign of [-1,1]){
     let off=(seed*(17+k+d)+37*sign+3700)%(b-A),list=[];
     for(let i=0;i<num;i++){
       let n=0;while(st.some(([j])=>reserved.has(j+off))){off=(off+1)%(b-A);if(++n>=b-A)return {bad:"placement",k,d,A};}
       const plan=st.map(([j,e])=>[j+off,e*sign]);list.push(plan);
       for(let [j,e] of plan){reserved.add(j);if(e<0)init.add(j);}
       off=(off+1)%(b-A);
     }
     gadget[[k,d,sign]]=list;
   }
 }
```

Replace the old balanced-digit repair logic, from `let q=rem[k]` to just before `used.push`, by:

```js
   let q=rem[k], begin=String(q), entries=0;
   for(let [d,bits] of levels(k)){
     if(!q)break;
     let base=1n<<BigInt(bits), r=q%base;
     if(r<0n)r+=base;
     if(r>base/2n||(r===base/2n&&q<0n))r-=base;
     let sgn=r<0n?-1:1,num=Number(r<0n?-r:r);
     const B=gadget[[k,d,sgn]];
     for(let t=0;t<num;t++){for(const [j,e] of B[t]){put(j,e);repairs++;}entries++;}
     q=(q-r)/base;
   }
   if(q)return {bad:"digit cap",k,pre,begin,rem:rem.map(String),used};
```

Leave the original direct coefficient check in place and replace the bottom witness check with:

```js
const v=close(193536,0,0,1,16384,32n,[10,24,42,58,75],0);
if(v?.flips!==196607||v.repairs!==2058||v.reserved!==9406||
 v.used[4][1]!=="-454693379798909568155")throw Error(JSON.stringify(v));
console.log(v);
```
