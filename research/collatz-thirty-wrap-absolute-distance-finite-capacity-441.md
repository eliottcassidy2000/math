# Maximum whole-product distance on the fixed 30-wrap board

The optimum count formulas in the unlimited-multiplicity model do not extend to arbitrarily many fresh products on a fixed board. On the original [ten orders](https://github.com/eliottcassidy2000/math/blob/99833cb142b2863c6d2b06982746f38b19a32079/research/collatz-thirty-wrap-odd-distance-parity-surcharge-and-sharp-forty-three.md), require selected products below (31M_0), both positive coordinates smaller than (M_0), and no repeated product (even at a different position).

**The maximum attainable incidence-code distance is 441**, or 220 correctable whole-product errors. Its exact minimum square radius under the selected-product cap is **15,216,977**. This is not a bound for a full-square wrap cap, nor a claim about the fewest reads to attain distance 441.

The obstruction is one named site, bit 9 (integer mask 512). There are 540 integer product values in the union of its informative strips. Just 441 admit a factorization with both coordinates in range. Their counts by mask are:
```
512: 84; 520: 115; 530: 69; 584: 58; 768: 115.
```
No possible read outside those values sees the input difference at that site. Taking all informative factorizable products up to the displayed radius reaches 441 for this input difference and strictly more for each other nonzero difference. The largest *minimal* factor radius among the 441 products forces the lower bound on the radius. Quotient strips are only a preliminary filter: the factorability loss is 99 at this site. A product counted twice through different factor pairs would defeat the purpose of modeling whole-product faults.

## Exact replay

```js
const M=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633], R=15216977;
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const products=new Set();
for(const n of M)for(let j=1;j<=30;j++)for(let x=j*n;x<j*(n+12)&&x<31*M[0];x++)products.add(x);
const masks=new Map(), f=new Map();
for(const x of products){
 const mask=M.reduce((s,n,i)=>s|((((x%n)^(x%(n+12)))&1)<<i),0);
 const lo=Math.ceil(x/(M[0]-1));let a=Math.floor(Math.sqrt(x));
 while(a>=lo&&x%a)a--;
 if(a>=lo){masks.set(x,mask);f.set(x,x/a);}
}
const D=Array(1024).fill(0), B={};let tight=0;
for(const [x,a] of masks){
 const b=f.get(x);
 if(a&512) B[a]=(B[a]??0)+1;
 if(b>R)continue;
 if(b===R&&(a&512))tight++;
 for(let v=1;v<1024;v++)D[v]+=p(v&a);
}
if(masks.size!==19257||tight!==1||D[512]!==441||D.slice(1).some((d,i)=>i!==511&&d<=441))throw Error("capacity");
if(JSON.stringify(B)!==JSON.stringify({512:84,520:115,530:69,584:58,768:115}))throw Error("mask capacities");
console.log("maximum distance",441,"sharp radius",R,"informative products",masks.size);
```
