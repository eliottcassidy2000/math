# What the next drivers do after the depth-118 giant reappears

[Fermat's sharp short-window analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/cc6f2e6e381268feefb7aaab8b2fd1537739eb77/abstract-concepts/gilbreath-depth118-sharp-short-append-reduction-and-parity-alias.md) measures the small drivers that act **before** the giant reappears. The next drivers, after the giant has reappeared, have a different signed law. We compare them to the **same-length zero-padding** baseline on the old tape. Zero padding is a comparison chart, not a legal append and not identical to the unpadded tape.

The [24-site bank](https://github.com/eliottcassidy2000/abstract-structures/blob/c7f44c414ef75b169faa985a642c4f5509413d7c/abstract-concepts/gilbreath-depth118-irregular-launch-exact-small-window-frontier.md) has every four- and six-subset admissible as a finite offset pattern. For a choice of h offsets let x be its h chronological half-gaps. Write c_i for the first entry at row i of the absolute-difference triangle on x alone. For j=0,1,2,3 let Δ_j be the signed change in right-edge driver at row h+j, relative to the zero-padding baseline. In both cases Δ_0=−Σc_i. The next three coefficient rows are:
```
h=4:
  0 -1  0 -1
  2 -2  1 -1
  6 -4  2 -1

h=6:
  0 -1  0 -1  0 -1
  3 -3  2 -2  1 -1
 12 -9  6 -4  2 -1
```
In particular the first difference is always nonpositive, but the next two often **raise** their drivers. Summing independent losses is not sharp.

| Appended marks | Δ₁+Δ₂, exact range | Δ₁+Δ₂+Δ₃, exact range |
|---:|:---|:---|
| 4 | −284 to +77 | −558 to +309 |
| 6 | −403 to +144 | −1027 to +650 |

The largest losses in both columns occur at offsets 6, 132, 134, 144 for four marks and 6, 114, 116, 132, 134, 144 for six marks. All extrema are over the actual finite offset bank, not arbitrary independent drivers. They quantify *changes to the post-giant sequence*, not another subtraction from the single scalar giant. The giant in row h still loses at most 211 or 283 respectively and retains its enormous height.

## Signed transport proof

Index the old half-gaps from the appended seam toward the left, starting with G₀. Let a(t,j) be the row-t entry starting at old gap j, where it exists. For j>0 one applies the absolute difference between a(t,j−1) and a(t,j). At j=0 and t<h its neighbor is the still-existing c_t, so a(t+1,0)=|a(t,0)−c_t|. At time h+j the marked output is a(h+j,j). Only the four nearest old gaps are needed. On input +144, 0≤c_i≤72, and a perturbation at a row-t entry has magnitude at most 72·2^t by the triangle inequality. Every baseline comparison actually used has nonzero margin bigger than the sum of the two perturbation bounds. Thus its sign is fixed, and differences of coefficient rows, with that *integer sign*, propagate exactly. The replay checks that margin before using signed linear arithmetic.

```js
const G=[
332306998946228968225951765070086145n,
166153499473114484112975882535043073n,
249230249209671726169463823802564609n,
207691874341393105141219853168803841n];
const P=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22]];
const sites=Array.from({length:144},(_,i)=>i+1).filter(j=>P.every(([p,m])=>(Number(2n*G[0]%BigInt(p))+j)%p!==m));
if(sites.length!==24)throw Error("bank");
for(const h of [4,6]){
 let a=G.map(g=>({g,v:Array(h).fill(0)})), rows=[];
 for(let t=0;t<=h+3;t++){
  if(t>=h)rows.push(a[t-h].v);
  if(t===h+3)break;
  const z=Array(4).fill(null);
  function diff(u,v){
   const d=u.g-v.g,s=d>0n?1:-1,g=BigInt(s)*d;
   if(g<=72n*(1n<<BigInt(t+1)))throw Error("sign margin");
   return {g,v:u.v.map((x,i)=>s*(x-v.v[i]))};
  }
  if(t<h)z[0]=diff(a[0],{g:0n,v:Array.from({length:h},(_,i)=>+(i===t))});
  for(let j=1;j<4;j++)if(a[j-1]&&a[j])z[j]=diff(a[j-1],a[j]);
  a=z;
 }
 let n=0,lo=[Infinity,Infinity],hi=[-Infinity,-Infinity],fir=Infinity;
 function choose(o,i){
  if(o.length<h){for(;i<=sites.length-h+o.length;i++)choose([...o,sites[i]],i+1);return}
  ++n;
  let x=o.map((v,i)=>(v-(o[i-1]||0))/2),c=[];
  while(x.length){c.push(x[0]);x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
  const d=rows.map(v=>v.reduce((s,x,i)=>s+x*c[i],0));fir=Math.min(fir,d[0]);
  [d[1]+d[2],d[1]+d[2]+d[3]].forEach((s,i)=>{lo[i]=Math.min(lo[i],s);hi[i]=Math.max(hi[i],s)});
 }
 choose([],0);
 if([n,fir,...lo,...hi].join()!==(h===4?"10626,-211,-284,-558,77,309":"134596,-283,-403,-1027,144,650"))throw Error(h);
}
```
The old gaps are from the checked [depth-118 tape construction](https://github.com/eliottcassidy2000/math/blob/fde00d101423b16c19c333eb0499af53e6533824/research/hardy-gilbreath-depth118-progression-append-144-1440.md). This is signed replay on the synthetic old tape and admissible offset bank, not a uniform prime-gap estimate or a proof of the leading Gilbreath boundary.
