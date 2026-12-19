# Three tribonacci clocks: exact local avoidance at every odd prime power

**PROVED by finite exact read-row certification.** No maximal-period, irreducibility, or distinct-coset assumption. The [seven-slot distinct-coset test](weil-chan-pak-tribonacci-five-slot-zero-stencil.md) remains stronger with its extra hypotheses.

Take any three sequences obeying x_(j+3)=x_(j+2)+x_(j+1)+x_j modulo p^e, each with a primitive initial triple (at least one entry not divisible by p). In every interval of the following length some slot has **all three** values nonzero modulo p^e:
```
10    if p=3 or 5 and e=1,
 9    for every other odd prime-power case.
```
Both constants are sharp including reducible primes; the binary case fails for every length modulo two.

## Exhaustive finite reduction

For n slots form integer read rows r_i by advancing the cubic recurrence from the three coordinate rows. Over a field, the zero mask of any nonzero seed is contained in the mask seen at the cross-product of two independent rows. If its vanishing rows span a plane, choose a basis of that plane; if they span a line, include a second independent row to keep every vanishing row. If the mask is empty take any cross-product. The initial coordinate rows guarantee the required ranks. Thus a bad window exists iff three of these cross-product masks cover the full index set.

For a fixed n, outside the primes dividing a nonzero cross-product coordinate or nonzero three-row determinant, every mask coincides with one of the rational masks. This bounds the exceptional set by {2,3,5,7,11,13} at n=9, adding only 37 at n=10. The exact OR check gives no nine-slot cover over Q or at any odd exceptional prime other than 3 and 5. No odd prime has a ten-slot cover. The same bound works at every prime power by reduction to its prime. To improve at 3 and 5, check the primitive seed classes modulo 9 and 25 using normalization at the first unit coordinate. Neither ring has a nine-slot cover, and now reduction to its square handles every higher power.

## Sharpness and scope

The integer seeds (0,−1,0), (2,0,−1), (1,−3,2) have exact zero slot sets {0,2}, {1,4,5}, {3,6,7} on the first eight slots; their union is the entire window and all seeds are primitive at every prime. Over F_3 a nine-slot cover is given by (1,0,2),(1,1,0),(0,1,0); over F_5 take (1,0,2),(1,2,2),(0,1,0). At two the reads repeat every four, and the two seeds (0,0,1),(1,1,0) already cover complementary zero positions forever. The recurrence transition is invertible, so the upper bounds hold on any consecutive interval, not only at the initial seed.

The statement concerns three arbitrary primitive recurrence tapes at a **single modulus**. There is no assertion about a fixed prime-gap tape having the requisite recurrence, or about one slot working simultaneously across different primes. It does not imply Chan–Pak exact coverage.

Node replay:

```js
function rows(n){
 const r=[[1,0,0],[0,1,0],[0,0,1]];for(let i=3;i<n;i++)r.push(r[i-1].map((x,j)=>x+r[i-2][j]+r[i-3][j]));return r.slice(0,n);
}
const cross=(a,b)=>a.map((x,i)=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function factors(x,U){x=Math.abs(x);if(!x)return;for(let p=2;p*p<=x;p++)if(x%p===0){U.add(p);while(x%p===0)x/=p;}if(x>1)U.add(x);}
function exceptional(r){
 const U=new Set();
 for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++){const w=cross(r[i],r[j]);for(const x of w)factors(x,U);
 for(let k=j+1;k<r.length;k++)factors(dot(w,r[k]),U);}
 return [...U].sort((a,b)=>a-b);
}
function cover(r,p){
 const red=p?x=>(x%p+p)%p:x=>x,B=new Map(),n=r.length,F=(1<<n)-1;
 const save=w=>{
   let z=0;for(let i=0;i<n;i++)if(!red(dot(w,r[i])))z|=1<<i;
   if(z)B.set(z,w);
 };
 for(let j=0;j<n;j++)for(let i=0;i<j;i++){
   const w=cross(r[i],r[j]).map(red);if(w.some(Boolean))save(w);
 }
 const arr=[...B];
 for(const [x,a] of arr)for(const [y,b] of arr)for(const [z,c] of arr)if((x|y|z)===F)return [a,b,c,x,y,z];
 return null;
}
function squareCover(n,p){
 const r=rows(n),q=p*p,F=(1<<n)-1,B=new Set();
 function f(w){let z=0;for(let i=0;i<n;i++)if(dot(w,r[i])%q===0)z|=1<<i;B.add(z);}
 for(let i=0;i<q;i++)for(let j=0;j<q;j++)f([1,i,j]);
 for(let i=0;i<q;i+=p)for(let j=0;j<q;j++)f([i,1,j]);
 for(let i=0;i<q;i+=p)for(let j=0;j<q;j+=p)f([i,j,1]);
 for(const x of B)for(const y of B)for(const z of B)if((x|y|z)===F)return true;
 return false;
}
for(const n of [9,10]){
 const r=rows(n),ex=exceptional(r),bad=[0,...ex].filter(p=>p!==2&&cover(r,p));
 if(String(ex)!==(n===9?"2,3,5,7,11,13":"2,3,5,7,11,13,37"))throw Error("bad-prime list");
 if(String(bad)!==(n===9?"3,5":""))throw Error("cover");
}
if(squareCover(9,3)||squareCover(9,5))throw Error("square cover");

```
