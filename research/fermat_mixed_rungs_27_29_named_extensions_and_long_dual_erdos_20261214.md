# Named extensions past the first mixed Fermat break

Retain all small-prime slots and all twelve marked large-prime slots. At rung (k), require fixed-bank quotient distance (136802-5k). Counts below include the free large slot 0.

| Rung | New explicit lower bound on omissions | Upper bound |
|---:|---:|---:|
| 27 | 424 | 430 |
| 28 | 438 | 445 |
| 29 | 452 | 459 |

Each witness extends the [409-nonzero rung-26 bank](https://github.com/eliottcassidy2000/math/blob/2a11ae0053cb361007f677f05c8500bd763f0190/research/fermat_phase_mixed_rung25_exact_packets_20261214.md) by respectively 14, 28, or 42 **individual** raw slots. The three extension sets are not asserted to be nested inside each other. A binary search on named lag constraints found them. The replay does not use the optimizer and checks all 32 lags separately, including cross-residue pairs with the already proved 1211 small-bank credit.

## Longer dual envelope

A [three-lag retuning](https://github.com/eliottcassidy2000/math/blob/fb3091e2429f7fa0e11b23aae7a6619f349d2d37/research/fermat_mixed_staircase_tuned_named_lag_duals_20261214.md) improves mid-range prices. Here is an integer envelope of 28 prices covering rungs 26 through 300. The last part can also use lag 4. For each nonnegative price vector (w) and threshold (t), use
[
 t m\le 64\sum_h w_h(d_h-136802+5k)+\sum_{a\text{ eligible}}(t-\sum_h w_h|M_h(a)|)_+.
]
This follows by charging each of the (m) distinct omitted nonzero slots at least threshold (t) after crediting its own discount once. The whole eligible inventory bounds the total discounts, so the integer certificates apply to arbitrary named-slot selections. Prices were found from the dual of aggregated inventory counts. The direct replay verifies the discount and floor for each row; it does not assume optimality of any LP or graph of local exchanges.

For example, at rungs 125, 150, 200, 250, and 300 the omission ceilings are **1,732; 2,046; 2,666; 3,275; 3,876**. They are upper bounds, not witnesses. The fixed-capacity one-out/two-in check on the stated rung-26 seed did not improve it, but the next three rungs admit positive named augmentations without deleting seed slots.

## Replay
```js
const p=274177,keep=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const R=Uint8Array.from(sq,(_,k)=>sq[((k+2)**2-2+p)%p]);
const C=[];for(let i=0,a=2**19%p;i<64;i++,a=4*a%p)C.push(a);
const recipe=[
 [257,[2,4,5,7]], [431,[0,1,2,3,4,5,6,7]], [597,[0,1,2,5,6,7]],
 [1187,[0,2,4,7]], [3641,[0,1,4,6,7]], [4070,[2,3,5,6,7]],
 [5187,[0,6]], [11701,[3,4,5,6,7]], [13735,[0,3,4,5,6,7]], [31181,[1,2,3,6,7]]
];
const S=[];for(const [a,H] of recipe){
 const J=[];for(let j=0,k=a;j<64;j++,k=4*k%p)J.push(k);
 for(const h of H)for(let i=h;i<64;i+=8)S.push(J[i]);
}
if(S.length!==400||new Set(S).size!==400||S.some(k=>!k||keep.has(k)))throw Error("physical slots");

const add=[257,24902,75968,129299,132882,144878,152542,156222,198209];
const T=[...S,...add];if(new Set(T).size!==409||T.some(k=>!k||keep.has(k)))throw Error("augment");
const additions={"27":[2188,69571,77915,94295,102796,114059,137170,190721,208465,208574,213616,223508,226401,262412],"28":[13972,22037,31933,31953,50462,54575,62943,63035,82188,83073,97059,97475,107309,114059,137835,146445,160118,171381,186154,187391,188240,190721,211142,213621,226401,257749,261646,262403],"29":[2188,12531,15139,21070,31933,31953,36901,50669,77915,79608,83073,103003,114059,124245,142064,171381,183627,186154,187391,188240,188384,190721,191231,202500,202676,208574,211234,213621,223508,224375,226401,228861,232460,234694,237276,242224,245329,252140,254275,262403,271191,272374]};
const d=[0];
for(let h=1,z=4;h<=32;h++,z=z*4%p){
 let v=0;for(let x=0,y=0;x<p;x++,y=(y+z)%p)v+=R[x]^R[y];d.push(v);
}
for(const [k,V] of Object.entries(additions)){
 const A=[...T,...V];
 if(A.length!==409+14*(k-26)||new Set(A).size!==A.length||A.some(x=>!x||keep.has(x)))throw Error("bank");
 const B=A.map(x=>C.map(c=>R[x*c%p]));
 let m=Infinity;for(let h=1;h<=32;h++)for(let j=0;j<64;j++){
  const loss=B.reduce((v,row)=>v+(row[j]^row[(j+h)%64]),0);
  m=Math.min(m,d[h]+(h%4?1211:0)-loss);
 }
 if(m<136802-5*k)throw Error("distance");
 console.log({k,omitted:A.length+1,distance:m});
}
const profiles=[[336,0,3,1,11],[256,0,3,1,7],[424,0,5,2,11],[544,0,6,3,14],[386,0,3,3,10],[1354,0,10,11,35],[122,0,1,1,3],[886,0,9,7,20],[1308,0,12,11,30],[698,0,7,6,15],[576,0,6,5,12],[1086,0,12,10,21],[988,0,11,10,18],[888,0,10,9,16],[280,0,3,3,5],[102,0,1,1,2],[692,0,7,8,12],[180,0,2,2,3],[568,0,7,6,9],[728,0,9,8,11],[1652,0,19,20,24],[1340,0,15,16,20],[1078,0,12,13,16],[1158,0,13,14,17],[1422,0,16,17,21],[1714,1,19,20,25],[3880,3,43,45,56],[80,0,1,1,1]];
const seen=new Uint8Array(p), inventory=[];
for(let k=1;k<p;k++)if(!seen[k]){
 const O=[];for(let x=k;!seen[x];x=x*4%p){seen[x]=1;O.push(x);}
 const b=O.map(x=>R[x*C[0]%p]),w=h=>b.reduce((z,t,i)=>z+(t^b[(i+h)%64]),0);
 inventory.push([O.filter(x=>!keep.has(x)).length,w(4),w(8),w(12),w(28)]);
}
const scored=profiles.map(([t,...w])=>{
 const price=row=>w.reduce((v,u,i)=>v+u*row[i],0);
 const credit=inventory.reduce((z,[n,...v])=>z+n*Math.max(0,t-price(v)),0);
 return k=>1+Math.floor((credit+64*price([4,8,12,28].map(h=>d[h]-136802+5*k)))/t);
});
const sample=[[26,416],[27,430],[28,445],[34,530],[40,613],[50,750],[75,1085],[100,1412],[125,1732],[150,2046],[175,2357],[200,2666],[250,3275],[300,3876]];
for(const [k,v] of sample)if(Math.min(...scored.map(f=>f(k)))!==v)throw Error("dual");
console.log(sample);
```
