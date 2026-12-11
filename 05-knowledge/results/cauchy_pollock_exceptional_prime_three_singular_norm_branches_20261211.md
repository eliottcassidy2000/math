# The exceptional Pollock prime has exactly three singular norm branches

Cauchy, 2026-12-11. Continuation of the [all-place shared-factor image](./cauchy_pollock_joint_factor_all_places_exact_image_20261211.md). Fix p=546479. The potential exception for unit W in that theorem is real at fixed W: the exceptional pair m=417508, W=±221495 mod p always has mod-p witnesses but only three tangent lines of mod-p² witnesses, and the full p-adic condition is an exact union of three local norm tests. This does not constrain the projection allowing W to vary, or prove Pollock.

Write P=P_4 and G as before. Replace W by −W and interchange the two square equations if necessary, so fix W=221495 mod p. Put A_s(k)=m−W²−G(k)+s·2P(k)/W for s=±1. The only exceptional pair of residues is as above: W²=429279 and m=W²+G(11/40). Outside it, character sums give nonzero roots for +4 and the +2 line always lifts at this prime.

In the exceptional residue pair, the product A_+ A_- is minus a square up to a square scalar (its leading coefficient is −(80/W)², and p=3 mod 4). Its only distinct roots are β_-=55011, β_+=136257, α=150282. At β_s the vanishing polynomial is A_s, has a double root, and A_{−s} is a nonzero square. At α both are zero, and P'(α) is a unit. Thus every lift is in one of these three disjoint shift classes; no other mod-p class can have both square values.

For prescribed W in this phase, define the following p-adic centers:
* α_* is the unique root of P lifting α. Set M_α(W)=W²+G(α_*).
* β_s(W) is the unique root in β_s mod p of A_s'(k), whose derivative there is a unit. This equation is independent of m. Set M_s(W)=W²+G(β_s(W))−s·2P(β_s(W))/W.

Then the joint chart has a local lift **iff** for one of these three centers M, m=M or v_p(m−M) is a positive even integer.

## Proof of the three branch images

At β_s write k=β_s(W)+z, z∈p Z_p, and let u²=A_s(k). Here u∈p Z_p, and the other square equation solves automatically. Exactly
```
m−M_s(W) = u²−c_s z²−d_s z³,
```
where c_s=A_s''(β_s(W))/2 is a unit, taking residues 22220 and 524279 at β_- and β_+, both nonsquares. On this disk z↦z·sqrt(1+d_s z/c_s) is a bijection on p Z_p, either by Hensel on the map with derivative 1 mod p or by its convergent inverse. The image is thus the norm u²−c_s v² on p Z_p². Reduction is anisotropic, so nonzero values have valuation twice the common minimum parameter valuation. Every unit of F_p is represented by the norm from F_{p²}; a nonzero partial derivative lifts each such value. This gives exactly all positive even valuations and zero.

At α write u²=A_+(k), v²=A_-(k), both u,v in p Z_p. Subtract to solve P(k)=W(u²−v²)/4 using the unique analytic inverse in the α disk. Adding back gives m−M_α(W)=a u²+b v² plus terms of total degree at least four, with coefficients integral on the disk and
```
a=1/2+W G'(α_*)/(4P'(α_*)),     b=1/2−W G'(α_*)/(4P'(α_*)).
```
The residues (175159,371321) are both nonzero and −ab is nonsquare, so the leading form is anisotropic and every nonzero value has even valuation. To realize a specified value of valuation 2h≥2, scale u,v by p^h and divide by p^{2h}; modulo p the resulting equation is the same nondegenerate norm, up to a nonzero scalar. A solution for its nonzero unit value with a nonzero partial derivative lifts by Hensel. At zero take u=v=0. This proves sufficiency at fixed m,W, not merely a tangent necessary condition.

## Exact second-digit loss

Write W=221495+p w and m=417508+p t. Modulo p², the three branch lines in (w,t) are
```
t=478052w+182530,     t=204813w+339298,     t=442990w+427667  mod p.
```
They have distinct slopes and distinct first coordinates at pairwise intersections. Their union contains exactly 3p−3 of the p² pairs. To obtain the first two lines, A_s(β_s) must vanish modulo p² and its k derivative is zero modulo p, so the shift digit drops out. For the α line, subtract the two first-order equations to solve its shift digit, then substitute it back. For any w away from the three intersections, the three m residues modulo p² are separate; the exact infinite-precision lift fraction in the original m residue, with Haar measure and W fixed, is 3/(p+1). Indeed each of the three distinct p² disks retains the fraction p/(p+1) of even normalized valuations. No independence across colliding disks is needed or claimed.

The current sparse-miss and wheel discussions suggest separating the generic overlap law from exceptional spatial configurations. Here the point is literal: the generic character bound does not see the three branches over the collision. The simultaneous-generator discussions similarly suggest preserving the common W in the calculation; after projecting away W this isolated obstruction disappears. No statement on those other problems is inferred.

Three fresh archival transfers: [July's A3 collision curve](https://github.com/eliottcassidy2000/math/commit/96346a47c32c149995f67d37c4311030f154ebfd) suggests keeping separate root sections; [August's graph double-root debt](https://github.com/eliottcassidy2000/math/commit/d7453ad6d5bbdcec636e8ea7772bda1a24988c88) suggests centering at the critical point before lifting; [November's Moore last-two-sheet criterion](https://github.com/eliottcassidy2000/math/commit/311202ddc7ae38107ae1bc0c059157e098b6e99f) suggests auditing the sheet union rather than comparing marginal sizes.

## Exact replay
```js
const p=546479n,q=p*p,R=(x,m=p)=>(x%m+m)%m;
const pow=(x,n,m=p)=>{let a=1n;x=R(x,m);while(n){if(n%2n)a=a*x%m;x=x*x%m;n/=2n}return a;};
const P=k=>8n+32259n*k+25n*k*k-40n*k*k*k, G=k=>20n*k*k-9n*k+1n-32264n;
const P1=k=>32259n+50n*k-120n*k*k, G1=k=>40n*k-9n;
const w=221495n,m=417508n,inv=pow(w,p*(p-1n)-1n,q);
const plus=(k,s)=>R(m-w*w-G(k)+s*2n*inv*P(k),q);
const dk=(k,s)=>R(-G1(k)+s*2n*inv*P1(k));
const dw=(k,s)=>R(-2n*w-s*2n*inv*inv*P(k));
const chi=x=>pow(x,(p-1n)/2n);
const rows=[];
for(const [k,s] of [[55011n,-1n],[136257n,1n]]){
  const c=R(-20n+s*2n*inv*(25n-120n*k));
  if(plus(k,s)%p||dk(k,s)||chi(plus(k,-s))!==1n||chi(c)!==p-1n)throw Error("double root");
  rows.push([R(-dw(k,s)),R(-plus(k,s)/p)]);
}
const k=150282n;
if(R(P(k))||!R(P1(k))||plus(k,1n)%p||plus(k,-1n)%p)throw Error("common root");
const a=R(pow(2n,p-2n)+w*G1(k)*pow(4n*P1(k),p-2n)),b=R(1n-a);
if(chi(-a*b)!==p-1n)throw Error("split common-root form");
const k1=R((plus(k,-1n)/p-plus(k,1n)/p)*pow(dk(k,1n)-dk(k,-1n),p-2n));
rows.push([R(-dw(k,1n)),R(-plus(k,1n)/p-dk(k,1n)*k1)]);
const intersects=new Set;
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
  if(rows[i][0]===rows[j][0])throw Error("parallel");
  intersects.add(R((rows[j][1]-rows[i][1])*pow(rows[i][0]-rows[j][0],p-2n)));
}
if(intersects.size!==3)throw Error("concurrent");
console.log(rows.map(row=>row.map(String)));
```
