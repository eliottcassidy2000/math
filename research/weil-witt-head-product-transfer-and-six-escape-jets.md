# A head-product transfer between the order-25 and order-75 Witt windows

The matching dimensions in the [order-25 window](https://github.com/eliottcassidy2000/math/blob/a0900af022a0e5a72d614bd00931b350a83dd541/research/weil-witt-three-sector-first-weight-and-slot-cap.md) and [order-75 window](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63356cb59a50f0962f90ca89c2249db2e8ab92e3/sources/witt-order75-no-second-tails-through-117-and-cap76-census.md) come from one exact map. Work on the heads and first tails only, with no original slot caps. At p=5, e=2, multiplication by **(xy(x−y))^25** carries order 25 to order 75 and shifts total weight by 75. It is onto through target weight **120**. At weight **121** it misses exactly **six** directions, all at repaired tail degree six. The six-dimensional cokernel in that tail degree is stable in every higher head degree. No assertion about the full six-variable intersection beyond the known second-tail exclusions follows.

## Transfer and local escape jets

Use [Fermat's polynomial carry splitting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d46fae1d01c58dc33f9fe1e5cd4137ed66875d8b/sources/fermat-witt-three-sector-carry-splitting-pascal-rank.md). On the four-variable subring this conjugates all three source valuations to their linear-chart forms at **every** cutoff. In coordinates with head forms x,y,u=x−y, the collapsing first tails are A,B,A−B. To see why it works, distribute the carry monomials to the original slot with exponent greater than p/2; that shift has raw order strictly greater than the replaced tail's order p in its own chart. Both inverse shifts preserve their local filtration. The shear tail is exactly the difference of the two shifted tails. The shift preserves total weight, not original separate slot degrees.

For any odd p, let V_s(N,k) be the resulting simultaneous cutoff-s space in head degree N and repaired tail degree k. Put
```
a_s(j)=max(0,ceil((s−pj)/2)), P=xyu.
```
Multiplication by P^m injects V_s(N−3m,k) into V_(s+2m)(N,k). Its image is exactly the target polynomials divisible by P^m, because in each sector P has raw order 2. The local difference is visible in just the jets of the tail coefficient with collapsing tail exponent j, from head order a_(s+2m)(j) through m−1. The kernel of these three banks is precisely the image; all three distinct linear factors then divide each head coefficient to order m. Thus in any head degree the cokernel dimension is at most
```
J=3 sum_(j=0)^k max(0,m−a_(s+2m)(j)).
```
In particular the map is automatically onto whenever pk≤s (then every a_(s+2m)(j) is at least m). It attains J whenever N≥3(a_s(0)+m)−1: for a vector of k+1 head polynomials, interpolate the full length-(a_s(0)+m) jets at the three distinct head points. The scalar jet map is onto because its kernel consists precisely of multiples of the product of the three full line powers, and source rank minus that kernel is exactly the target dimension. Change the constant tail basis at each point to its collapsing/spectator basis and prescribe the escape jets while setting all required vanishing jets to zero. Thus this is an eventual exact cokernel, not just a defect estimate. Once J is attained, it stays attained: multiply by a linear form nonzero at the three points (e.g. x+y), which acts injectively on the quotient by P^m.

## The quinary first break and stable six-jet difference

Here s=25,m=25. Tail degree ≤5 is transported at every weight. At tail degree 6 the only affected coefficient in each chart is the pure sixth power of the collapsing tail; its order threshold is 23 rather than 25. Two jets in each chart give six possible escape directions in all.

| Target weight | 113 | 114 | 115 | 116 | 117 | 118 | 119 | 120 | 121 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Order 25, weight minus 75 | 0 | 2 | 5 | 11 | 21 | 34 | 52 | 74 | 96 |
| Order 75, first two digits | 0 | 2 | 5 | 11 | 21 | 34 | 52 | 74 | 102 |

The Pascal ranks below give the table, and at weight 121 the tail-six pieces have dimensions two and eight. This attains the upper bound six there and proves stability in that piece. In particular every order-75 direction of weights 118–120 that only uses the first two digits comes by the stated transfer; the calculation does not exclude genuine second-tail directions at those weights.

The [stable Frobenius overlap chart](https://github.com/eliottcassidy2000/math/blob/d5ed33074eec8b4869af6bc645ccbd9cc63e42b7/research/weil-witt-aligned-frobenius-cycle-overlaps-exact-distance.md) motivates comparing named local reports rather than their dimensions. [Fixed-slot residue pooling](https://github.com/eliottcassidy2000/math/blob/a2039d2563664b9ae33c03313aa24d10de4a027b/research/weil-witt-pooled-bidegrees-residue-vandermonde.md) provides a distinct exact Vandermonde model, retaining genuine original bidegrees rather than these repaired tail grades. [The binary-site plateau height obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/4c4de68f4967111587eca54fcbaac3b2b848872d/abstract-concepts/gilbreath-binary-site-prime-wheel-exact-height-divisor.md) gives an unrelated leading-edge analogue: the marked obstruction to a lift is not determined by the mere equality of the low-order counts.

## Replay

For each k, keep the first two sector's allowable columns x^a y^(N−a) A^i B^(k−i). Dehomogenize y=1 in the third chart. On substituting x=1+u, A=U+B, the forbidden row (h,t) has entry binom(i,h)binom(a,t), with t<a_s(h). No Witt carry is being discarded; the fixed carry-splitting is the conjugacy just proved.

```js
const count=(s,D,p=5)=>{
 const m=x=>(x%p+p)%p;
 const A=h=>Math.max(0,Math.ceil((s-p*h)/2));
 const C=Array.from({length:D+1},()=>Array(D+1).fill(0));
 for(let n=0;n<=D;n++)for(let j=0;j<=n;j++)C[n][j]=j===0?1:m(C[n-1][j]+C[n-1][j-1]);
 let total=0;const parts=[];
 for(let k=0;k*p<=D;k++){const N=D-k*p;let n=0;const bank=new Map();
 for(let i=0;i<=k;i++)for(let a=A(i);a<=N-A(k-i);a++){n++;const row=new Map;
 for(let h=0;h<=i;h++)if(C[i][h])for(let t=0;t<A(h)&&t<=a;t++)if(C[a][t])row.set(h*(D+1)+t,m(C[i][h]*C[a][t]));
 while(row.size){let z=-1;for(const key of row.keys())z=Math.max(key,z);const v=row.get(z);
 if(!bank.has(z)){let inv=1;while(m(v*inv)!==1)inv++;for(const [q,w]of row)row.set(q,m(w*inv));
 bank.set(z,row);break;}
 for(const[q,w]of bank.get(z)){let x=m((row.get(q)||0)-v*w);if(x)row.set(q,x);else row.delete(q);}
 }
 }
 const d=n-bank.size;parts.push(d);total+=d;
 }
 return {D,total,parts};
};
const expected0=[0,2,5,11,21,34,52,74,96],expected1=[0,2,5,11,21,34,52,74,102];
for(let i=0;i<expected0.length;i++){
 const x=count(25,38+i),y=count(75,113+i);
 if(x.total!==expected0[i]||y.total!==expected1[i])throw Error([i,x,y]);
 if(i===8&&(x.parts[6]!==2||y.parts[6]!==8))throw Error("tail six");
}
```
