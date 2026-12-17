# The eight-mover exact covers cannot mix valuations above the effective cutoff

At threshold 1/16 on odd numerators of a dyadic denominator Q_original, take eight speeds. Put J=min v_2(speed), then divide the speeds and the denominator by 2^J (the case of interest has Q_original>2^J). **If the effective denominator Q=Q_original/2^J is at least 512, any cover by these eight speeds is single-valuation.** This removes the upper cutoff in [Hardy's finite census](https://github.com/eliottcassidy2000/math/blob/327a54277aead2e73d7e1ac4905e5a3ec20097da/research/hardy-lonely-runner-four-dyadic-grids-shared-anchor-cost.md). It applies to eight movers covering a grid by themselves, not to failure with additional anchors intervening. For the original census model v_2(speed)<4, the finite cases Q_original=512,1024 are already in Hardy's census; for Q_original>=2048 any mixed list has min valuation <=2 and hence is excluded by the new theorem. Together with the homogeneous coset law, this proves the count 15 Q_original / 256 for all dyadic Q_original>=512 in that model.

## 1. Every minimum-valuation speed comes with its top-bit partner

Use folded odd residues (identify signs) in the cyclic multiplicative group G=(Z/Q)^*/{+1,-1} of size Q/4. A runner of effective modulus M>=32 blocks exactly 1/8 of the grid: the reduced products hitting the bad range have odd magnitudes 1,3,...,M/16-1. A speed with M<=16 blocks none (the threshold is strict for blockers). Each speed therefore blocks at most 1/8 of the grid, and an eight-cover must be exact, with every row nonempty. After normalization at least one speed is odd. The masks of the even speeds factor through the reduction G -> (Z/(Q/2))^*/{+1,-1}; all their Fourier coefficients at a primitive G-character vanish.

The odd-speed bad interval indicator has **nonzero** Fourier coefficient at a primitive character: its generating polynomial is not divisible by X^(|G|/2)+1 since its support is nonempty and no two marks share the same reduction to the half modulus. In a cyclic 2-power group the latter polynomial is the minimal polynomial of a primitive character value. Convolution for the odd-speed exact-cover sum therefore forces the *odd-speed multiplicity polynomial* to be divisible by X^(|G|/2)+1. Since it has degree <|G|, multiplicities are equal across the two halves. This proves pairing, with the odd parts paired as u and u+Q/2 up to sign. It uses named residue positions, not just aggregate capacity.

Dilate all phases so that one pair has odd part 1 on the quotient, and write q=Q/2. On the folded /q grid this pair blocks exactly the odd magnitudes below q/8, the reference band R. Each other odd pair has weight 2 and bad radius 1/8 at modulus q. Each valuation-one speed has weight 1 and bad radius 1/16 at modulus q. Each valuation-two speed has weight 1 and bad radius 1/16 at q/2. Any higher valuation has effective modulus dividing q/4, and R projects onto its entire folded group. Hence it cannot have a nonempty bad row disjoint from R.

## 2. Only thirteen candidates can be disjoint from R

For an inverse odd part u at effective modulus m, take its centered representative 0<u<m/2. A candidate row is the folded pullback of the odd residues u z mod m, where z runs over its bad interval. For the first two types m=q, and disjointness requires ||z u/q|| >= 1/8 for odd z through q/8-1 or q/16-1, respectively.

Here is a short way to bound all such u without searching as q grows. Intersecting the four conditions z=1,3,5,7 on x=u/q in [1/8,1/2] leaves the isolated points 1/8 and 3/8, and intervals [9/56,7/40], [9/40,15/56], [25/56,1/2], centered for this argument at c=1/6,1/4,1/2. The isolated points have even numerator for q>=256. On an odd progression with z fixed mod the denominator of c, the fractional part of zc is fixed and z(x-c) moves by a constant step of absolute size <1/4 (using step 2 for c=1/2). Hence the path cannot jump across the forbidden open arc of length 1/4. The first term in the progression is in the intended allowed lift of [1/8,7/8], by the listed intervals.

* At c=1/6, use residue 5 mod 6 for x>=c and 1 mod 6 for x<=c. The last z in the progression gives |u-q/6| <= q/(24z). In both types z>=q/16-6 and the resulting bound is <5/3 for q>=256. Only the nearest odd integer to q/6 remains; it is (q/2+b)/3 with b=+1 when q=4 mod 6 and b=-1 when q=2 mod 6.
* At c=1/4, use residue 3 mod 4 on the positive side and 1 mod 4 on the negative side. The bound |u-q/4| <= q/(8z) with z>=q/16-4 is <3, so the only odd candidates are q/4 +/- 1.
* At c=1/2, the last odd z in the full band gives 0<q/2-u <= 3q/(8z). Thus the positive difference is 1 or 3 for the first type, and 1, 3 or 5 for the second.
* At valuation two the modulus m=q/2 requires every |u z|_m >= m/4. The signed allowed lift [m/4,3m/4] on the circle has width exactly 1/2 after normalization, and the odd numerator positions avoid its endpoints. Consecutive steps of 2u therefore all use the unique shortest signed displacement, -2d where d=m/2-u is positive odd. The last odd z=m/16-1 gives dz<=m/4, hence d=1 or 3 for m>=128.

This gives five odd-pair candidates, six valuation-one candidates and two valuation-two candidates. The proof only needs a list containing every possibility, not a claim about arbitrary independent choices of these candidates.

## 3. The same small conflict certificate works at every large q

Build the conflict graph on the thirteen listed candidates: an edge need only certify one shared folded odd numerator. A mixed exact cover would give an independent subset containing at least one weight-one vertex and with total weight six after the reference pair. The certificate below finds **53 edges** for each of the two classes q mod 3, and checks that the maximum mixed independent weight is **5**, not 6. It is not a check through a largest q.

For the symbolic certificate put D=128 and write the inverse labels u=(a q+b_U)/12. A shared numerator has affine form r=e q/D+b, with odd b. Each row certificate finds an odd source z=c q/D+d below its bad cutoff and checks u z=sign*r mod m. The constant term must vanish (b_U d=sign*12b). With g=q/m, the remaining congruence is exactly
`
a c q+a d D+b_U c-sign*12e == 0 mod (12 D/g).
`
The modulus divides 1536. A power of two at least 4096 is divisible by its full 2-part, so checking the expression at q=4096 or 8192 proves it for **all** powers in the corresponding class mod 3. The search allows 0<=e<=D/2 and 0<=c<=D/k with k=(8 or 16)*g, so all strict range conditions verified at that class's smallest q persist by the affine slopes. All offsets b,d are odd and q/D is even. The remaining q=256,512,1024,2048 are certified on the same thirteen-vertex list by literal residue arithmetic.

The heterogeneous cover exclusion is therefore uniform; the number of live masks does not grow with q. This strengthens the finite eight-mover grid result, not the unrestricted sixteen-runner conjecture.

## Exact replay (JavaScript)

```js
function universal(par){
const D=128, q0=(par===1?4096:8192); // odd q mod 3 = par
const b6=q0%6===2?-4:4;
const A=[[0,6,-36],[0,6,-12],[0,3,-12],[0,3,12],[0,2,b6],[1,6,-60],[1,6,-36],[1,6,-12],[1,3,-12],[1,3,12],[1,2,b6],[2,3,-36],[2,3,-12]];
const W=new Map(); // certified conflicting pairs
for(let e=0;e<=D/2;e++)for(let b=-127;b<=127;b+=2){
 if(e*q0/D+b<=0||e*q0/D+b>=q0/2)continue;
 let M=[];
 for(let i=0;i<A.length;i++){const [j,a,bU]=A[i], g=j===2?2:1, k=(j===0?8:16)*g;
 outer:for(const sg of [1,-1]){const d=sg*12*b/bU;if(!Number.isInteger(d)||d%2===0)continue;
  for(let c=0;c<=D/k;c++){
    if(c*q0/D+d<=0||c*q0/D+d>=q0/k)continue;
    if((a*c*q0+a*d*D+bU*c-sg*12*e)%(12*D/g)!==0)continue;
    M.push([i,c,d,sg]);break outer;
  }
 }
 }
 for(let u=0;u<M.length;u++)for(let v=u+1;v<M.length;v++){let X=M[u],Y=M[v],k=X[0]*13+Y[0];if(!W.has(k))W.set(k,[e,b,X,Y]);}
}
let best=0,sets=[];
for(let b=0;b<8192;b++)if(b&~31){let ok=true,w=0;for(let i=0;i<13;i++)if(b>>i&1){w+=(i<5?2:1);for(let j=i+1;j<13;j++)if((b>>j&1)&&W.has(i*13+j))ok=false;}if(ok&&w>=best){if(w>best){best=w;sets=[];}sets.push(b);}}
return {par,size:W.size,best,sets,edges:[...W.keys()].sort((a,b)=>a-b)};
}
function setup(Q){
const q=Q/2, wp=(a,m)=>((a%m)+m)%m,mag=(a,m)=>Math.min(wp(a,m),wp(-a,m));
function inv(a,m){let b=m,c=1,d=0;while(b){let z=Math.floor(a/b);[a,b]=[b,a%b];[c,d]=[d,c-z*d]}return wp(c,m);}
const b=q%6===2?-1:1;const A=[[0,q/2-3],[0,q/2-1],[0,q/4-1],[0,q/4+1],[0,(q/2+b)/3],[1,q/2-5],[1,q/2-3],[1,q/2-1],[1,q/4-1],[1,q/4+1],[1,(q/2+b)/3],[2,q/4-3],[2,q/4-1]];
const P=A.map(([j,u])=>{const m=Q/(1<<Math.max(1,j)), v=inv(u,m);return {j,u,m,v,in:r=>mag(v*r,m)*(j===0?8:16)<m};});
let g=[],W=[];
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){let r=1;while(r<q/2&&!((P[i].in(r)&&P[j].in(r))))r+=2;if(r<q/2){g.push(i*13+j);W.push([i,j,r]);}}
return {Q,P,g};
}
for (const r of [1,2]) {
 const x=universal(r);
 if(x.size!==53 || x.best!==5) throw Error(JSON.stringify(x));
}
for (const q of [256,512,1024,2048]) {
 const {g}=setup(2*q);
 let best=0;
 for(let z=32;z<8192;z++){
  if(g.some(e=>(z>>(e/13|0)&1)&&(z>>(e%13)&1)))continue;
  let w=0;for(let j=0;j<13;j++)if(z>>j&1)w+=(j<5?2:1);
  best=Math.max(best,w);
 }
 if(g.length!==53 || best!==5) throw Error([q,g.length,best]);
}
```
