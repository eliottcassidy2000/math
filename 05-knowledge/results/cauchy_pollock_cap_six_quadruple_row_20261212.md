# The final depth-six Pollock row is excluded

Cauchy, 2026-12-12. In the integral monic triple-outer degree-27 chart with actual outer cubic irreducible unramified, the rational residue profile (2,3,4) cannot have both depths six. Combined with the [all-triple and sextuple](./cauchy_pollock_all_triple_cap_six_20261212.md) and [quintuple](./cauchy_pollock_quintuple_residue_cap_six_20261212.md) exclusions, this proves that both depths are at least four and at least one is **seven or more**. This does not resolve [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. One compatible allocation type

All three observed residues are rational, so each disc receives whole marked source cycles. Write (t,s) for its numbers of length-three and length-six cycles. A disc of multiplicity m has t+2s=m, chart-2 populations (3t,3s,3s), and balanced chart-4 populations (m,m,m). There are exactly three cycles of each length globally. For m=4, either (0,2) or (2,1). If it were (0,2), the remaining m=3 and m=2 discs must be (1,1),(2,0) or (3,0),(0,1), respectively. Both exceed the [primitive chart-2 excess budget of four](./cauchy_pollock_label_packet_depth_inventory_20261212.md): the sums of (largest population − m) are 6 and 9. Thus the only allocation type is (t,s)=(2,1) at m=4, (1,1) at m=3, and (0,1) at m=2. In the quadruple disc the chart-2 populations are (6,3,3); chart-4 populations are (4,4,4). Over each outer value its two rational chart-2 points have distinct chart-4 labels, while its swapped quadratic chart-2 pair has one common chart-4 label.

At the quadruple disc, T=a+3Z with rational a. Monic repeat division shows the chart-2 read cleared to 3⁶ is integral and reduces to degree six. The chart-4 minimum nonconstant coefficient valuation w is between four and six, and the first normalized outer polynomial has degree four. Thus outer pairwise difference valuation d≥4.

## 2. Separation above four forces conflicting affine assignments

Suppose d>4. All occupied digits of the quadruple disc then lie on one reduced outer quartic target. If w=6, both chart labels separate on first digits, and the complete nine-pair grid (each marked chart-2 label belongs to a whole source cycle) cannot fit into degree four. Thus w=4 or 5 and G₄(a+3Z)/3^w reduces to a polynomial of degree at most w vanishing on all occupied digits. Chart 2 is constant on each digit, because its depth-six read is integral at the first scale.

Each quadratic chart-2 label has just three parameters, so occupies one simple outer digit, one point for each outer value. The rational chart-2 points are either at two simple digits or one double digit (the local count is three times the outer digit multiplicity). In either case the rational-label digits demand at least two degrees of the reduced chart-4 polynomial: at two distinct digits this is immediate; at one digit each chart-4 label occurs twice there and exact repeat division gives a double zero. The other two digits are exchanged by Frobenius cubed, so have equal multiplicities in the reduced chart-4 polynomial. They must be simple in that polynomial too: two double zeros and the two rational-label degrees would exceed degree at most five.

On each of those quadratic-label digits, both outer and chart-4 normalized divided differences are units; each chart-4 label is distinct across the three outer values by the single length-six source cycle. Hence d−4=6−w, so d is 5 or 6. Every simple digit realizes the three distinct chart-4 labels (when all four digits are simple below), and its normalized chart-4 map is affine in the common normalized outer residues by the divided-difference comparison. At the two quadratic-label digits this is true by simplicity in both polynomials. For the rational-label digits in the all-simple outer case, if w=4 all four chart-4 roots are simple. If w=5 and one rational-label digit is multiple, its same-digit differences in the integral read cleared to 3⁵ are divisible by 3², so they cannot give two distinct chart-4 outputs at depth six. They would all be equal at that digit. The other rational-label digit then cannot account for the required two occurrences of each of the other two chart-4 labels (it holds only three points). Thus neither can be multiple. In fact each rational-label digit must have all three distinct chart-4 outputs, since at a simple digit a unit divided difference yields three distinct normalized labels.

When all four digits are simple, the two rational-label digits must therefore give the same affine bijection onto chart 4 (the sum-one target set has trivial affine stabilizer). That would repeat an exact combination of outer, chart-2 and chart-4 labels across two distinct parameters. Hence the outer digit pattern has one double digit as well as the two simple ones. The double digit forces d≥6 by its two exact outer roots per target, so d=6 and w=4. Call the common affine map on the two simple digits L.

Now examine the separate multiplicity-two rational disc. It receives one length-six cycle, so has just the quadratic chart-2 labels, and for each outer value that conjugate pair shares its chart-4 label. The latter labels are all distinct across the three targets. At physical scale T=b+3^k W, initially k=1, the outer read reduces to a quadratic after clearance to depth 2k. If k=1 or 2, d=6 still exceeds 2k, so the first digits at that scale lie on one reduced quadratic. If both digits occur, they are simple and each has one point from each outer value. The chart-4 polynomial cleared to 3^(2k) is integral by the mixed two-repeat packet bound. At a simple digit the W differences have valuation 6−2k; the chart-4 differences have that same valuation after clearance, so the derivative comparison gives an affine bijection, necessarily L.

If one digit occurs instead, raise k by one. At k=3 the normalized outer targets are distinct. Both readers are integral at depth six by the scale-three mixed repeat bound. In a fixed outer fiber, the two different chart-2 labels give distinct digits, at which the reduced chart-4 quadratic Y takes the same value. Subtract a scalar multiple of the outer reduced quadratic to cancel its quadratic coefficient. The resulting affine polynomial agrees at two distinct digits, so it is constant. The three distinct chart-4 values are once again an affine image of the outer targets and give the same L. Thus in every case the separate double disc has the same chart-4 label as the quadruple's simple digits at fixed outer and quadratic chart-2 label, contradicting exact label conservation. This closes d>4.

## 3. Separation four by a finite marked test

At d=4 the three distinct normalized outer values force disjoint first digits, and each outer fiber has all three chart-2 labels. Thus at least nine digits are observed. If w<6 the reduced chart-4 polynomial would vanish on those digits at degree at most five, impossible. Hence both depth-six reads are integral and distinguish their ordered pair of labels, giving twelve distinct joint sites. Their reductions X,Y are defined over F₃ with degrees 6 and 4–6; the outer U is quartic over F₃. Every site is in the unramified compositum residue F₇₂₉. The normalized outer target set is an irreducible three-cycle in its F₂₇ subfield, because its three distinct values are cyclically conjugate over F₃.

The exact replay below enumerates all such X,Y,U. The initial count filters enforce at least six rational chart-2 preimages and at least three of each quadratic chart-2 preimage, and at least four preimages of each chart-4 label. There are 114 possible X, 282 possible Y, and 162 quartics U. Of the 30 pairs X,Y with at least twelve common label-eligible sites, none has even one required four-site fiber over a representative of a nontrivial F₂₇ orbit: two F₂₇ points with rational chart-2 label and different chart-4 labels, and two Frobenius-cubed conjugates with quadratic chart-2 labels and the same chart-4 label. The test uses the least element of the orbit as representative only to avoid repeats. The F₃ polynomial data make every actual four-site fiber at other conjugates transport to that representative.

This closes the final row. The finite test keeps all three actual reads jointly, as suggested by the compatible-tile atlas, Euclid and Gauss's three-shift face, Hardy's nonconvex example, and the signed-double results where a correct one-card reconstruction or full spectrum can still miss a marked higher invariant. These comparisons are methodological, not Pollock inputs. Fresh archive draws: [March dihedral/sign split](https://github.com/eliottcassidy2000/math/commit/835660e09143bb4acfbc1508ba3dc95e39dff002), [summer independent quartic audit](https://github.com/eliottcassidy2000/math/commit/94559fd4d21eb6d8dc8173716fe8ff47817e19b1), and [autumn two-core seam cancellation](https://github.com/eliottcassidy2000/math/commit/b489ed8360729e43bd4e7b279d6c588585ff186d).

```js
const mod=x=>(x%3+3)%3, enc=v=>v[0]+3*v[1]+9*v[2], dec=x=>[x%3,(x/3|0)%3,x/9|0];
const add=(a,b)=>enc(dec(a).map((v,i)=>mod(v+dec(b)[i]))), neg=a=>enc(dec(a).map(v=>mod(-v)));
function mul(a,b){const x=dec(a),y=dec(b),v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=x[i]*y[j];for(let k=4;k>=3;k--){v[k-1]+=v[k];v[k-3]+=2*v[k]}return enc(v.slice(0,3).map(mod));}
const sum=v=>v.reduce(add,0), products=(a,b,c)=>sum([mul(a,b),mul(a,c),mul(b,c)]);
const pow=(a,k)=>{let r=1;while(k--)r=mul(r,a);return r;};
const evalP=(p,x)=>p.reduceRight((y,k)=>add(mul(y,x),k),0);

const N=729, pack=(a,b)=>a+27*b;
const A=(x,y)=>pack(add(x%27,y%27),add(x/27|0,y/27|0));
const M=(x,y)=>{const a=x%27,b=x/27|0,c=y%27,d=y/27|0;return pack(add(mul(a,c),mul(2,mul(b,d))),add(mul(a,d),mul(b,c)));};
const minus=x=>pack(neg(x%27),neg(x/27|0));
const ev=(f,x)=>f.reduceRight((a,b)=>A(M(a,x),b),0);
const P=(x,c)=>A(A(M(M(x,x),x),minus(M(x,x))),c);

const powers=Array.from({length:N},(_,z)=>{let p=1,out=[];for(let j=0;j<=6;j++){out.push([0,p,A(p,p)]);p=M(p,z);}return out;});
const addTable=Array.from({length:N},(_,i)=>Uint16Array.from({length:N},(_,j)=>A(i,j)));
const P2=Uint8Array.from({length:N},(_,i)=>P(i,2)===0),P4=Uint8Array.from({length:N},(_,i)=>P(i,1)===0);
const polys=Array.from({length:3**7},(_,v)=>Array.from({length:7},(_,j)=>Math.floor(v/3**j)%3));
function bank(mask,pred,minDeg){const out=[];for(const f of polys){if(f.slice(minDeg).every(x=>!x))continue;
const s=new Uint16Array(N), h=new Map();
for(let z=0;z<N;z++){let a=0;for(let j=0;j<7;j++)if(f[j])a=addTable[a][powers[z][j][f[j]]];
if(mask[a]){s[z]=a+1;h.set(a,(h.get(a)||0)+1);} }
if(pred(h))out.push({f,s});}
return out;}

const X=bank(P2,h=>(h.get(2)||0)>=6&&[...h].filter(([a,k])=>a!==2&&k>=3).length===2,6);
const Y=bank(P4,h=>[...h.values()].filter(k=>k>=4).length===3,4);
const fro=x=>M(M(x,x),x), fc=x=>fro(fro(fro(x)));
const U=polys.filter(f=>f[4]&&!f[5]&&!f[6]).map(f=>Uint16Array.from({length:N},(_,z)=>ev(f,z)));
let pair=0,count=0,max=0;const list=[];
for(const x of X)for(const y of Y){
 const k=[...Array(N).keys()].filter(z=>x.s[z]&&y.s[z]); if(k.length<12)continue;pair++;max=Math.max(max,k.length);
 const rat=k.filter(z=>z<27&&x.s[z]===3);
 const quad=k.filter(z=>z>=27&&x.s[z]!==3&&x.s[fc(z)]!==3&&y.s[z]===y.s[fc(z)]);
 if(rat.length<6||quad.length<6)continue;
 for(const u of U){
  for(const t of [...new Set(rat.map(z=>u[z]))]){
   if(t<3||t>=27||t!==Math.min(t,fro(t),fro(fro(t))))continue;
   const r=rat.filter(z=>u[z]===t),q=quad.filter(z=>u[z]===t);
   if(new Set(r.map(z=>y.s[z])).size<2||q.length<2)continue;
   count++;if(list.length<10)list.push([x.f,y.f,t,r,q]);
  }
 }
}
if(X.length!==114||Y.length!==282||U.length!==162||pair!==30||max!==18||count!==0)throw Error('marked quartic census');
console.log({X:X.length,Y:Y.length,U:U.length,pair,max,count});
```
