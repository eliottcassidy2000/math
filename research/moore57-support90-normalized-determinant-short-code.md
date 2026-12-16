# Separate valuation and unit in the Moore-57 exterior determinant

Conditional on the 90-site equality layout, split the exterior determinant into 2^v u with u odd. Using [Gauss's two determinant formulas](https://github.com/eliottcassidy2000/math/blob/0ec971460782dd894222c2bcd038a0fe9a687fbe/research/gauss-moore57-support90-exterior-gram-determinant-cycle-decoder.md), the exact valuation v and the lowest 17 bits of u recover a marked sign's lengths; 26 bits recover the pooled lengths. Add mod-3 nullity and the sharp widths become 13 and 25. Add both nullity and cycle count and the pooled width becomes 23. Unlike a fixed determinant modulus, this is a split code: the position of the first nonzero bit is given separately.

For mod-3 nullity use the sum of min(4,3^v3(l)) over even lengths l, from the Laurent polynomial −(S+1)^4/S². The all-ones term does not change this nullity: it vanishes on the −1-primary space and is a square-zero relative update on the complementary invertible space. No Moore example is needed for the following exact replay.

```js
function seq(t){const a=[2n,BigInt(t)];while(a.length<=45)a.push(BigInt(t)*a.at(-1)-a.at(-2));return a}
const a=seq(7), b=seq(8), D=l=>(a[l]-2n)*(b[l]-(l%2?-2n:2n)), bank=[];
function parts(s,k,L,P){if(!s){bank.push([L,P]);return}for(let l=k;l<=s;l++)if(l===s||s-l>=l)parts(s-l,l,[...L,l],P*D(l));}
parts(45,5,[],1n);
const pool=new Map();
for(let i=0;i<bank.length;i++)for(let j=i;j<bank.length;j++){
 const [L,P]=bank[i],[M,Q]=bank[j],K=[...L,...M].sort((a,b)=>a-b);
 pool.set(K.join(),[K,14n*P*Q/5n]);
}
if(bank.length!==643 || pool.size!==102928) throw Error('partition banks');
function clash(xs,k,style){
 const seen=new Map(),mask=(1n<<BigInt(k))-1n;
 for(let [L,n] of xs){
  let v=0;while(!(n&1n)){v++;n>>=1n;}
  const q=L.reduce((s,l)=>s+(l%2?0:l%9===0?4:l%3===0?3:1),0);
  const x=[v,n&mask,style?q:0,style===2?L.length:0].join();
  if(seen.has(x))return [seen.get(x),L];
  seen.set(x,L);
 }
 return null;
}
for(const [xs,ks] of [[bank.map(([L,P])=>[L,19n*P/10n]),[17,13,13]],[[...pool.values()],[26,25,23]]])
 for(let i=0;i<ks.length;i++) if(clash(xs,ks[i],i)||!clash(xs,ks[i]-1,i))throw Error([ks[i],i]);
```

At width 12 the one-sign pair (5,6,7,7,7,13) and (5,5,5,6,7,17) ties even with both extra marks. At width 22 the marked pooled code still confuses (5,7,7,7,7,16,17,24) and (5,5,7,8,12,13,13,27). This is exact compression on the partition banks, not a proof of existence or nonexistence.
