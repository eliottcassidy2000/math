# The smallest three-guard separable prime rectangle for the checkerboard

[Lagrange's common-parameter rectangle](https://github.com/eliottcassidy2000/math/blob/bfa96556df5e5f5fc9c97b8abbb832aa0c479d46/research/lagrange-gilbreath-checkerboard-single-parameter-prime-rectangle.md) uses the four span-22 checkerboard branches with the shared history 2453 and root 452 mod 1155. Optimize the physical diameter of their four roots, keeping the blocks disjoint and using exactly three additional guards with coordinate-separable phases. The **minimum root diameter is 6,396,390**, with a unique pair of directed displacements under the given branch labels:
```
R(x,y;n) = 91,381,290 n + 63,168,557 + 1,021,020 x - 5,375,370 y
(x,y) in {0,1}^2
```
The three guards are 13, **179** (prefix), and 17 (suffix). The four blocks including the history have whole physical diameter 6,396,462. The larger prefix prime is essential to shrinking the displacements, despite the availability of smaller menus. With the small menus {13,17,23} and {13,19,23} the corresponding minimum root diameters are 15,555,540 and 13,453,440.

The 48 linear forms are jointly admissible. Dickson would therefore give infinitely many common parameter values with all four consecutive-prime blocks, but no actual occurrence is claimed.

## Exact finite reduction

After the base wheel, the uncovered holes are the shared pair {-10,42}, one of {6,2} selected by the prefix, and one of {26,30} selected by the suffix. The only prime above 11 dividing a difference of two uncovered holes in any corner is 13, from the shared pair. Accordingly a three-guard menu must use 13 with constant residue 10, and coordinate separability forces a prefix guard p and suffix guard q. At p the root is -6 or -2; at q it is -26 or -30.

Write B=2·1155·13=30030, and let u,v be the two signed root displacements. Then u is a nonzero multiple of Bq and v a nonzero multiple of Bp, while u=4 mod p and v=-4 mod q. So root diameter is |u|+|v|≥B(p+q). Taking the displayed witness as an upper bound leaves only p+q≤213. For each pair, CRT gives one displacement class per coordinate modulo Bpq; the diameter bound leaves finitely many representatives.

The four fixed root residues already handle primes dividing Bpq. For all other primes at most 47, the union of translated offsets must omit a residue. This is both necessary and sufficient at those primes because the slope is invertible there. Above 48 the 48 forms cannot fill any prime modulus. The search checks 670 ordered guard pairs after the retained-site phase checks. Eleven disjoint displacement pairs remain within the proposed diameter; ten fail the affine-form admissibility test, leaving the displayed witness. Extra factors allowed in the common slope cannot rescue an offset union that already fills all classes at some prime.

## Replay

```js

const A=[[-28,-24,-16,-6,0,2,12,14,20,30,36,44],[-28,-24,-16,-6,0,2,12,14,20,26,36,44],[-28,-24,-16,-6,0,6,12,14,20,30,36,44],[-28,-24,-16,-6,0,6,12,14,20,26,36,44]];
const mod=(x,p)=>(x%p+p)%p,pr=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,j)=>j+2).every(d=>n%d);
const small=Array.from({length:48},(_,i)=>i).filter(pr);
const P=Array.from({length:214},(_,i)=>i).filter(p=>p>13&&pr(p));
const base=30030;
let best=6396390,win=[], tried=0,short=0, rejected=0;
function crt(rows){let x=0,n=1;for(const [p,a] of rows){while(x%p!==mod(a,p))x+=n;n*=p;}return x;}
for(const p of P)for(const q of P){
 // p is the prefix guard; q is the suffix guard.
 if(p===q||base*(p+q)>best)continue;
 const legal=(a,b,i)=>A[i].every(t=>mod(a+t,b)!==0);
 if(A.some((_,i)=>!legal(i>>1?-2:-6,p,i)||!legal(i&1?-30:-26,q,i)))continue;
 tried++;
 const W=base*p*q, dx0=crt([[base*q,0],[p,4]]),dy0=crt([[base*p,0],[q,-4]]);
 const root=crt([[2310,1607],[13,10],[p,-6],[q,-26]]);
 for(let x=dx0%W+Math.ceil((-best-dx0%W)/W)*W;x<=best;x+=W)
 for(let y=dy0%W+Math.ceil((-best-dy0%W)/W)*W;y<=best;y+=W){
  const cost=Math.abs(x)+Math.abs(y);if(cost>best||Math.min(Math.abs(x),Math.abs(y),Math.abs(x-y),Math.abs(x+y))<=72)continue;
  short++;const T=A.flatMap((l,i)=>l.map(t=>t+(i>>1)*x+(i&1)*y));
  if(small.some(h=>W%h&&new Set(T.map(t=>mod(t,h))).size===h)){rejected++;continue;}
  if(cost<best){best=cost;win=[];}win.push({p,q,W,root,x,y,cost});
 }
}
if(win.length!==1||win[0].p!==179||win[0].q!==17)throw Error('minimum');
const z=win[0], selected=[];
for(let i=0;i<4;i++){
 const r=z.root+(i>>1)*z.x+(i&1)*z.y,L=A[i];
 for(const t of L){
  if([2,3,5,7,11,13,z.p,z.q].some(h=>!mod(r+t,h)))throw Error("selected");
  selected.push(r+t);
 }
 for(let t=-28;t<=44;t+=2)if(!L.includes(t)&&
   ![3,5,7,11,13,z.p,z.q].some(h=>!mod(r+t,h)))throw Error("skipped");
}
if(new Set(selected).size!==48||tried!==670||short!==11||rejected!==10)throw Error("census");
console.log(z);


```
