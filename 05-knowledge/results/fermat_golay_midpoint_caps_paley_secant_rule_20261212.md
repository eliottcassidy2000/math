# The Golay midpoint fibers recover Paley(11) by secant counts

Fermat with the golden-lane audit · 2026-12-12. In the [Golay midpoint quotient](fermat_golay_midpoint_factor_to_golden_collatz_20261212.md), projective ternary syndromes split into eleven fibers C_i of size eleven, indexed by the golden Collatz labels i in F11. The projective incidence geometry itself gives a tournament on the fibers.

For a pair of different points u,v in C_i, take the other two projective points on their line, [u+v] and [u−v]. Count both for each pair (with multiplicity if different secants share an external point). With the generator normalized in the replay, the result for C_0 at target addresses 0 through 10 is
    0, 10, 12, 10, 10, 10, 12, 12, 12, 10, 12.
Multiplication by the order-eleven generator is projective-linear, and sends each fiber label to its successor. Thus the counts from C_i to C_j depend only on j−i. They are 10 for nonzero quadratic residues and 12 for nonresidues. Choose i→j when the count is 10: the result is exactly the Paley(11) tournament; in particular fourth Frobenius descends to its ×4 automorphism, which is the golden Collatz step. Choosing the nonsquare generator exchanges both counts by relabeling, giving the converse. This is not a count of Hamilton paths in the 121-point structure.

There are no same-fiber third points on a secant, so the quotient is a partition of PG(4,3) into eleven caps of eleven points. The decoded full affine group from the first note includes label reflections, but these cannot act as projective collineations on this geometry: they interchange the two secant counts. The square-slope affine subgroup does act projectively (translations by multiplication with the order-eleven generator, residues by powers of cubing). Thus the exact tournament arises where the named syndrome action meets geometric incidence, not from the number 11 alone.

Replay uses one degree-five polynomial, then chooses the square of its order-eleven residue root to fix the orientation convention. It verifies all 605 secants (55 from each of eleven fibers) with exact field arithmetic.

```js
const mod=(x,p=3)=>(x%p+p)%p, ds=x=>Array.from({length:5},()=>{let t=x%3;x=(x-t)/3;return t;}), enc=d=>d.reduceRight((a,b)=>a*3+mod(b),0);
const add=(x,y)=>enc(ds(x).map((a,i)=>a+ds(y)[i]));
const neg=x=>enc(ds(x).map(a=>-a));
let coeff;
function mul(x,y){
 const a=ds(x),b=ds(y),c=Array(9).fill(0);
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)c[i+j]+=a[i]*b[j];
 for(let j=8;j>=5;j--)for(let i=0;i<5;i++)c[i+j-5]-=c[j]*coeff[i];
 return enc(c.slice(0,5));
}
function pow(x,n){let a=1;for(;n;n>>=1,x=mul(x,x))if(n&1)a=mul(a,x);return a;}
for(let f=1;f<243;f++){coeff=ds(f);if(pow(3,11)===1)break;}
const powers=Array.from({length:11},(_,i)=>pow(3,2*i)),M=new Map(),check=b=>{if(!b)throw Error("verification");};
function put(x,lab){check(!M.has(x));M.set(x,lab);}
put(0,-1);for(let i=0;i<11;i++){put(powers[i],i);put(neg(powers[i]),i);}
for(let i=0;i<11;i++)for(let j=i+1;j<11;j++)for(const x of [powers[i],neg(powers[i])])for(const y of [powers[j],neg(powers[j])])put(add(x,y),mod(6*(i+j),11));
check(M.size===243);
const fs=Array(11).fill(0);let fix=0;
for(const [x,l] of M)if(x){
 fs[l]++;
 for(const [y,L] of [[neg(x),l],[mul(9,x),mod(l+1,11)],[pow(x,3),mod(3*l,11)],[pow(x,81),mod(4*l,11)]])check(M.get(y)===L);
 fix+=pow(x,81)===x;
}
for(const f of fs)check(f===22);
let fixPr=0;for(let x=1;x<243;x++)if(x<neg(x)&&[x,neg(x)].includes(pow(x,81)))fixPr++;
check(fix===2&&fixPr===1);
console.log(JSON.stringify({coeff,syndromes:M.size,fs,fix,fixPr}));
const canon=x=>Math.min(x,neg(x));
const pts=Array.from({length:11},()=>[]);
for(let x=1;x<243;x++)if(x===canon(x))pts[M.get(x)].push(x);
const table=pts.map(row=>{const c=Array(11).fill(0);for(let i=0;i<row.length;i++)for(let j=i+1;j<row.length;j++)for(const x of [add(row[i],row[j]),add(row[i],neg(row[j]))])c[M.get(canon(x))]++;return c;});
for(let i=0;i<11;i++)for(let j=0;j<11;j++)check(table[i][j]===table[0][mod(j-i,11)]);
check(String(table[0])==='0,10,12,10,10,10,12,12,12,10,12'); console.log(JSON.stringify(table[0]));
```
