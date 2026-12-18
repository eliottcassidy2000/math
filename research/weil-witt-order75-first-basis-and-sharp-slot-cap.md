# The first order-75 Witt space: explicit basis and sharp named slot cap

For p=5, e=2, m=2 and common raw cutoff 75, the first surviving total weight is 114. At this weight the simultaneous intersection has dimension two. **Every nonzero member at weight 114 needs equal original slot cap 76.** In particular the second direction does not use the second tail: one first-tail digit suffices. The cap statement is only at the first total weight, not at every weight.

The first-weight result agrees with [the exclusion through 112](https://github.com/eliottcassidy2000/math/blob/d92c7fdca0b507387fe80b687bc43790664983a5/research/ramanujan-witt-order-75-no-three-sector-through-112.md) and [the algebraic exclusion at 113](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7ca205c320d5c81787f2e687fd0590282313eacb/sources/witt-order75-shear-degree113-excluded-first-degree114.md); the rank agrees with [Cauchy's independent replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0f289f1020067bc432434d728a0df0901ce31fff/sources/witt-depth-three-order75-three-sector-cap50.md). Here we extract and verify both named basis elements and keep track of the sharp cap at the boundary.

## Exact basis and membership

Write x,y for heads, z,w for their first tails, and u=x−y. A basis over F5 is
```
H = x^38 y^38 u^38
G = x^35 y^35 u^35 [ y^3(x+2y)z − x^3(y+2x)w + 3x^4 y^4 u ].
```
Weights are 1 for x,y and 5 for z,w. H is immediate. In either opposed sector the first tail term belonging to the collapsing slot contains its 35th head power, and all other terms contain at least the 38th head power. The raw orders are therefore at least 75.

For the shear, use X=U+V, Y=V in Witt addition, v=y, a=U1, b=V1. Then x=u+v, z=a+b+C(u,v), w=b and C=−uv^4−2u²v³−2u³v²−u^4v. The coefficient of a inside the bracket need not vanish, because a contributes order 5. The coefficient of b is
`v^3(u+3v)−(u+v)^3(2u+3v)`, divisible by u³ mod 5. The constant part of the bracket is `v^3(u+3v)C + 3(u+v)^4 v^4 u`; its u and u² coefficients cancel modulo 5. Thus the raw order is at least 75 for G also. The 76-weight named-slot coefficient of H is nonzero and head-only; that of G has a nonzero first-tail entry (e.g. x^71 y^38 z). No nontrivial combination can cancel both. This proves the exact cap once the dimension is established.

## Exact upper rank at weights 113 and 114

Use the [one-sector normal basis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md) and the [source matrices](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M34780.lean#L15-L42). The independent opposed-slot basis has terms X0^i X1^j X2^k R^r, with j<10, weight i+5j+25k+50r, order 2i+5j+75r and R=X0^25 X2−4X1^10. Take products with the same named basis of Y, order at least 75 in each slot; in weight D all slots have weight at least 38, so the cap D−38 includes the entire uncapped space. Substitute the full Witt addition through coordinate two. If S0=u+v and S1=a+b+C, the carry in S2 is exactly the integral ghost numerator
`(u^25+v^25−S0^25+5(a^5+b^5−S1^5))/25`.
Use exact division over the integers before reducing modulo 5. Reduce U1^10 to 4 U0^25 U2+R_U, with simultaneous slot names retained; retain only terms of order below 75. The kernel now imposes the third test exactly.

The rank pairs (columns, rank) are (2590,2590) and (2806,2804) in weights 113 and 114. The replay below also checks Hardy's cap-50 box: all 1849 opposed-sector directions fail to give a common nonzero polynomial when the third gate is imposed, including all 49 directions in the (50,50) corner. This is a local source computation using the normal-form crosswalk, not a new Lean compilation or a full certificate.

Archive comparison: the [Bass cut/cycle split](https://github.com/eliottcassidy2000/math/blob/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b/05-knowledge/results/bass_cut_cycle_ramanujan_klein.out) inspires testing whether the opposed tensor product survives another condition. The [polycube direction profiles](https://github.com/eliottcassidy2000/math/blob/48a7162da9b518ffd880962742e5d11a13bbb2e4/research/kurz-polycube-direction-deficit-ferrers-variance.md) suggest retaining named slot weights instead of their sum. The [Kakeya pinned-fiber ledger](https://github.com/eliottcassidy2000/math/blob/d74739aed89b1e65582dda3163adfcaa1a0dac80/05-knowledge/results/finite_field_kakeya_falconer_s659.out) suggests retrieving named witnesses in addition to their aggregate count: here the two different coefficient types certify cap 76.

```js
const scan = (cap,threshold=75,Dmax=2*cap,Dmin=0)=>{
const p=5,B=2*cap+2,P=[1,B,B**2,B**3,B**4,B**5],key=(...a)=>a.reduce((s,x,i)=>s+x*P[i],0),dig=(k,i)=>Math.floor(k/P[i])%B,m=x=>(x%5+5)%5;
const ad=(z,k,v)=>{let q=m((z.get(k)||0)+v);if(q)z.set(k,q);else z.delete(k)};
const mul=(a,b)=>{const c=new Map;for(const[i,v]of a)for(const[j,w]of b)ad(c,i+j,v*w);return c};
const bm=(a,b)=>{const c=new Map;for(const[i,v]of a)for(const[j,w]of b)c.set(i+j,(c.get(i+j)||0n)+v*w);return c};
const one=new Map([[0,1]]),sig0=new Map([[P[0],1],[P[1],1]]),sig1=new Map([[P[2],1],[P[3],1]]);[1,2,2,1].forEach((v,i)=>ad(sig1,key(i+1,4-i),-v));
const b0=new Map([...sig0].map(([k,v])=>[k,BigInt(v)]));
const b1=new Map([[P[2],1n],[P[3],1n]]);[1,2,2,1].forEach((v,i)=>b1.set(key(i+1,4-i),-BigInt(v)));
const pow=(f,n,prod,unit)=>{let a=unit;for(let i=0;i<n;i++)a=prod(a,f);return a};
const bunit=new Map([[0,1n]]);
const ghost2=new Map;
for(const [k,v] of pow(b0,25,bm,bunit))ghost2.set(k,-v);
for(const [k,v] of pow(b1,5,bm,bunit))ghost2.set(k,(ghost2.get(k)||0n)-5n*v);
for(const [k,v] of [[25*P[0],1n],[25*P[1],1n],[5*P[2],5n],[5*P[3],5n]])ghost2.set(k,(ghost2.get(k)||0n)+v);
const sig2=new Map([[P[4],1],[P[5],1]]);
for(const[k,v] of ghost2){if(v%25n)throw Error("Witt polynomial not integral");ad(sig2,k,Number((v/25n)%5n));}
const powlist=(q,n)=>{let a=[one];while(a.length<=n)a.push(mul(a.at(-1),q));return a};
const a0=powlist(sig0,cap),a1=powlist(sig1,Math.floor(cap/5)),rX=mul(a0[25],sig2);
for(const [k,v] of a1[10])ad(rX,k,-4*v);
const rY=new Map([[25*P[1]+P[5],1],[10*P[3],1]]);
const basis=[];
for(let w=0;w<=cap;w++){
for(let r=0;50*r<=w;r++)for(let d=0;50*r+25*d<=w;d++)for(let b=0;b<10&&50*r+25*d+5*b<=w;b++){const a=w-50*r-25*d-5*b;if(2*a+5*b+75*r>=threshold)basis.push({w,a,b,d,r});}
}
const filt=(out,k,v)=>{
 const b=dig(k,2);
 if(b>=10){const rem=k-10*P[2];filt(out,rem+25*P[0]+P[4],4*v);filt(out,rem+P[5]*B, v);return;}
 // R uses an extra sentinel bit past all six digit positions, does not collide.
 const f=Math.floor(k/(P[5]*B))%B;
 if(2*dig(k,0)+5*b+75*f<threshold)ad(out,k,v);
};
for(const a of basis){const base=mul(a0[a.a],a1[a.b]);a.z=mul(mul(base,pow(sig2,a.d,mul,one)),pow(rX,a.r,mul,one));a.y=mul(new Map([[a.a*P[1]+a.b*P[3]+a.d*P[5],1]]),pow(rY,a.r,mul,one));}
const tab=[];let witness=[];
for(let D=Dmin;D<=Dmax;D++){const bank=new Map();let n=0;
const pairs=basis.flatMap(a=>basis.filter(b=>a.w+b.w===D).map(b=>[a,b])).sort(([a,b],[c,d])=>Math.max(a.w,b.w)-Math.max(c.w,d.w));
for(const [a,b] of pairs){
 const shifted=mul(a.z,b.y);
 const row=new Map;for(const [k,v]of shifted)filt(row,k,v);n++;
 const cert=new Map([[n-1,1]]);
 while(row.size){let k=-1;for(const j of row.keys())k=Math.max(k,j);const v=row.get(k);
 if(!bank.has(k)){bank.set(k,[row,cert]);break;}
 const [old,cs]=bank.get(k);let f=0;while(m(f*old.get(k)+v)!==0)f++;
 for(const [i,w]of old)ad(row,i,f*w);for(const [i,w]of cs)ad(cert,i,f*w);
 }
 if(!row.size)witness.push({D,cap:Math.max(a.w,b.w),terms:[...cert].map(([j,v])=>[...pairs[j].map(({a,b,d,r})=>[a,b,d,r]),v])});
}
if(n)tab.push([D,n,n-bank.size]);
}
return {tab,witness,single:basis.length,carryTerms:sig2.size-2};
};
const a=scan(75,75,113,113), b=scan(76,75,114,114), c=scan(50);
if(JSON.stringify(a.tab)!=="[[113,2590,0]]")throw Error("weight 113");
if(JSON.stringify(b.tab)!=="[[114,2806,2]]" || b.witness.some(w=>w.cap!==76))throw Error("weight 114");
if(c.tab.some(t=>t[2]) || c.tab.reduce((s,t)=>s+t[1],0)!==1849)throw Error("cap 50");
console.log(a.tab,b.tab,c.tab);
```

### Additional whole-box exclusion

At equal original caps 60, the same residual rank test still has zero kernel in **every** total weight. The 138 one-slot basis elements give 19,044 opposed-sector product directions; each homogeneous block has full rank, including the 169 columns at weight 120. In particular the unrestricted minimum equal cap is now bracketed by 61 and 76; the exact 76 result above is specifically at weight 114. To reproduce this additional finite test run `scan(60)`, check that all reported kernel dimensions are zero and sum middle entries to 19044. This run is larger than the boundary checks.
