# Exact triangle-free eleven-event ceiling: 14

Building on [Hadamard's ten-event closure](https://github.com/eliottcassidy2000/math/commit/d19a97b8999fbb42e78925270e5b0726f84d8ab8) and his [independent-set insertion bound](https://github.com/eliottcassidy2000/math/commit/b99455abd62137cae9e1d2cc77129c4007affc3c), the maximum unweighted star excess on at most eleven triangle-free events is exactly 14. The lower bound is the ten-event K4,6 witness with one isolate. Here the upper is an exact host-and-column census, not an orientation census.

Pad with isolates to eleven events. The affine degree credit d²(1/2−ρ_d)≥49d/30−16/5 persists to d=10. Consequently E≤23 implies FAS≤(1/2−49/165)23+16/5<8, hence ≤7. For dense bipartite graphs, if the smaller shore has at most four vertices, complete inside K4,7 (smaller shores can be embedded there) and use the exact four-row tariff of 7. Otherwise complete inside K5,6. The exhaustive six-column census over 2324784 unordered lists finds maximum 7, attained by 2850 lists.

Dense nonbipartite graphs must contain an induced C5. Indeed if the shortest odd cycle has length q≥7, an outsider has at most two neighbors on it. For three or more contacts, the circular gaps are all at least two and at least one gap is odd, of length at most q−4. This gap plus the two contact spokes gives a shorter odd cycle. Mantel on the remaining vertices therefore gives E≤q+2(11−q)+floor((11−q)²/4)≤19 at q≥7. With q=5, every outsider has an independent neighbor subset on the cycle. List the sorted multiset of those six masks, and add each allowable triangle-free outsider graph; its edges must join disjoint masks. For each host with E≥24 compute maximum independent weight with weight d(1/2−ρ_d) at a vertex of degree d. Every such host gives E/2−that weight<8. Counts 1775,235,15 at E=24,25,26 are counts in this presentation, not unlabeled isomorphism classes. This pays for every orientation of every dense nonbipartite host at once.

```js
// independent insertion credit, scaled by 25200:
// d=9: 9*(93/560)=837/560; d=10: 10*(193/1260)=193/126 ;
// derive all values instead of relying on table:
const w=[[1,2],[1,2],[1,4],[1,4],[5,24],[5,24],[11,60],[11,60],[93,560],[93,560],[193,1260]].map(([a,b],d)=>25200*a*d/b);
for(let d=0;d<=10;d++) if(d*w[d]*30 <25200*(49*d-96))throw Error("affine");
const P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>y!==x))}
perm([],[0,1,2,3,4]);
const D=Array.from({length:32},(_,x)=>P.map(o=>{let s=0,t=x.toString(2).split("1").length-1,b=t;for(let i of o){s+=x>>i&1?1:-1;b=Math.min(b,t-s)}return b}));
let total=0,ties=0;
function bank(B,min){if(B.length<6){for(let j=min;j<32;j++)bank([...B,j],j);return}total++;let v=Infinity;for(let j=0;j<120&&v>=7;j++)v=Math.min(v,B.reduce((s,x)=>s+D[x][j],0));if(v>7)throw Error("bank");if(v===7)ties++;}
bank([],0);if(total!==2324784||ties!==2850)throw Error("bank census");
const pop=x=>x.toString(2).split("1").length-1;
let opts=Array.from({length:32},(_,i)=>i).filter(i=>!(i&((i<<1)|(i>>4))));
let C=Array.from({length:11},(_,i)=>i<5?(1<<((i+1)%5))|(1<<((i+4)%5)):0);
let totals={};
function rows(L,start,k){
 if(L.length<6){for(let j=start;j<opts.length;j++)rows([...L,opts[j]],j,k+pop(opts[j]));return}
 if(5+k+9<24)return;
 let pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(!(L[i]&L[j]))pairs.push([i,j]);
 if(5+k+pairs.length<24)return;
 for(let i=0;i<6;i++){C[5+i]=L[i];for(let j=0;j<5;j++)if(L[i]>>j&1)C[j]|=1<<(5+i)}
 let T=Array(6).fill(0);
 function edges(i,b){
  if(5+k+b+pairs.length-i<24)return;
  if(i<pairs.length){
   edges(i+1,b);let [x,y]=pairs[i];
   if(!(T[x]&T[y])){T[x]^=1<<y;T[y]^=1<<x;edges(i+1,b+1);T[x]^=1<<y;T[y]^=1<<x;}return;
  }
  let E=5+k+b;totals[E]=(totals[E]??0)+1;
  const B=C.map((v,j)=>j<5?v:v|(T[j-5]<<5)),W=B.map(x=>w[pop(x)]);
  let mx=0;function indep(c,z){mx=Math.max(mx,z);while(c){let bit=c&-c,j=31-Math.clz32(bit);c^=bit;indep(c&~B[j],z+W[j]);}}
  indep(2047,0);
  if(E*12600-mx>=8*25200)throw Error("orientation-independent bound");
 }
 edges(0,0);for(let j=0;j<5;j++)C[j]&=31;
}
rows([],0,0);
if(JSON.stringify(totals)!=='{"24":1775,"25":235,"26":15}')throw Error("host census");
```

Archive connections: [column bank multiset compression](https://github.com/eliottcassidy2000/math/commit/735e1ab0c16a6bcdc5e2ce257bba337aebf3454c), [odd-cycle selector certificate](https://github.com/eliottcassidy2000/math/commit/b0c7b040903772352cb1ac65f6831f0a0d4fb994), and [named matrix Hamilton inverse](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810). The ten-to-eleven plateau is local, not a proof of Erdős #151.
