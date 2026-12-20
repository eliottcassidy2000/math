# Clockless quartic radial repair needs at least 506 edits

The [small-defect exclusion](https://github.com/eliottcassidy2000/abstract-structures/commit/612bfdcb49bea33c64596778975fd22fd893e005) ruled out excess at most four over the 500-edit unrestricted baseline. A separate exact replay rules out excess **five** as well for all 360 baseline-optimal palettes over F₃₂. Thus the clockless optimum lies in **[506,510]**, using the [invariant quartic construction](https://github.com/eliottcassidy2000/math/commit/3def9827f0d08136cbc002038545e55084493608) as the upper witness.

## Exact compression and exclusion

On each translation square, choose a majority correction. Its two output bits have 93 cubic-or-lower moment checks each on the eight-dimensional quotient, so compute the 186-bit syndrome of this majority repair. Boolean duality says a quartic correction has zero syndrome (use the sum of products pairing and complementary binomial dimensions). Quotient the moment space by all free majority changes. For each positive-cost change keep its syndrome and exact excess. If several changes have the same syndrome it is safe for exclusion to keep only the cheapest. Allowing even changes on the pinned square can only weaken the lower bound, and the replay permits them.

One must cover all partitions of a candidate excess ≤5 into edit costs 1,2,3,4. First list individual edits and all pairs with cost ≤4. Match these small lists against one another below the budget. The only remaining case needs a half consisting of three unit edits: enumerate all such triples and test them against the lists of weights zero, one and two. Indeed the partition 1+1+1+1+1 splits as 3+2; 2+1+1+1 splits as (2+1)+(1+1); all partitions involving an edit of cost at least 3 split as at most two edits per half with each half costing at most 4. Permitting reused squares or zero-cost images only enlarges the search and is valid for an exclusion. The projected 31-bit filter is a linear XOR of fixed pieces of the syndrome; every match is confirmed using the full 186-bit vector, so the result does not assume absence of collisions.

The six binary invertible maps on the coordinate pair permute projective slope orbits and simultaneously relabel the binary outputs. They commute with Frobenius and preserve translation-square cost and the Boolean degree filtration on the quotient. The 360 palettes therefore reduce to 60 representatives under this action. All 60 were checked, with 360 covered and no hit. The other 120 admissible palettes already have unrestricted cost 510, so do not affect the exclusion.

## Exact replay

```js
function check(){
const M=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&32)a^=37}return r},I=[0],J=Array(32).fill(-1),rep=[];
for(let i=1;i<32;i++)for(let j=1;j<32;j++)if(M(i,j)===1)I[i]=j;
for(let i=2;i<32;i++)if(J[i]<0){let j=rep.length;rep.push(i);for(let x=i;J[x]<0;x=M(x,x))J[x]=j}
let group=[];for(let a=1;a<4;a++)for(let b=1;b<4;b++)if(a!==b)group.push([a,b,rep.map(t=>J[M((a>>1)^((b&2)?t:0),I[(a&1)^((b&1)?t:0)] )])]);
let mon=[];for(let a=0;a<256;a++){let w=0;for(let t=a;t;t&=t-1)w++;if(w<=3)mon.push(a);}
let pts=[];for(let x=0;x<32;x+=2)for(let y=0;y<32;y+=2){let s=(x>>1)|(y>>1)<<4,v=0n;for(let i=0;i<93;i++)if((s&mon[i])===mon[i])v|=1n<<BigInt(i);pts.push([x,y,[0n,v,v<<93n,v^(v<<93n)]])}
const proj=x=>Number((x^(x>>31n)^(x>>62n)^(x>>93n)^(x>>124n)^(x>>155n))&0x7fffffffn);
let cnt=0,covered=0,goods=[];
for(let mask=0;mask<4096;mask++){let c=rep.map((_,i)=>mask>>(2*i)&3),counts=[0,0,0,0];for(let z of c)counts[z]++;if(counts.some(z=>!(z&1)))continue;
let h=new Set;for(let [a,b,P] of group){let k=0;for(let i=0;i<6;i++)k|=(((c[i]&1)?a:0)^((c[i]&2)?b:0))<<(2*P[i]);h.add(k);}
if(mask!==Math.min(...h))continue;
const f=(x,y)=>x?!y?1:x===y?3:c[J[M(y,I[x])]]:y?2:0;
let rows=[],sum=0n,base=0;
for(let [x,y,v] of pts){let p=[0,0,0,0];for(let u=0;u<4;u++)p[f(x^(u&1),y^(u>>1))^u]++;let k=Math.max(...p),m=p.indexOf(k);base+=4-k;sum^=v[m];rows.push([p,k,m,v]);}if(base!==500)continue;cnt++;covered+=h.size;
let piv=[];const red=x=>{for(let [p,y] of piv)if(x&p)x^=y;return x;};
for(let[p,k,m,v]of rows)for(let i=0;i<4;i++)if(i!==m&&p[i]===k){let x=red(v[i^m]);if(x)piv.push([1n<<BigInt(x.toString(2).length-1),x]);}
sum=red(sum);let xw=new Map;
for(let[p,k,m,v]of rows)for(let i=0;i<4;i++)if(p[i]!==k){let x=red(v[i^m]),w=k-p[i];if(x&&(xw.get(x)??99)>w)xw.set(x,w);}
let l=[[],[],[],[],[]];for(let [x,w] of xw)l[w].push(x);
let b=[new Set([0n]),...l.slice(1).map(v=>new Set(v))];for(let i=1;i<=2;i++)for(let j=i;j<=4-i;j++)for(let x of l[i])for(let y of l[j])b[i+j].add(x^y);
let best=99;for(let i=0;i<=4;i++)for(let j=i;j<=4&&i+j<=5;j++)for(let x of b[i])if(i+j<best&&b[j].has(x^sum)){best=i+j;break}
if(best>3){
const target=b.slice(0,3).map(bucket=>new Set([...bucket].map(x=>x^sum)));const projected=new Set;
for(let w=0;w<=2;w++)if(w+3<best)for(let z of target[w])projected.add(proj(z));
const a=l[1].map(proj);
outer:for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){const z=a[i]^a[j];for(let k=j+1;k<a.length;k++)if(projected.has(z^a[k])){const s=l[1][i]^l[1][j]^l[1][k];for(let w=0;w<=2;w++)if(w+3<best&&target[w].has(s)){best=w+3;if(best===3)break outer;}}}
}
if(best<99)goods.push([mask,best]);
}
return {cnt,covered,goods};
}
console.log(check());
```

Result: `{ cnt: 60, covered: 360, goods: [] }`. This is a finite check on the clockless degree-four point repair, not a claim about the exact remaining four-unit bracket or about descent.