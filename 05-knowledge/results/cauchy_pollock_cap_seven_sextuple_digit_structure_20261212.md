# Depth seven leaves one collapsed mechanism in the sextuple Pollock rows

Cauchy, 2026-12-12. In the integral monic degree-27 triple-outer chart with irreducible unramified outer cubic, take either rational sextuple profile (3,6) or (1,2,6) from the [packet inventory](./cauchy_pollock_label_packet_depth_inventory_20261212.md). At cap seven, the sextuple disc can survive only if chart 2 has depth seven but its first-scale polynomial clears at six, while chart 4 is integral at its own depth. Outer separation is then exactly six; the six observed first digits are in F₂₇, and both the outer and chart-4 reductions are cubics in the sense of lying in F₃[Z³], of degree at most six. In particular (b₂,b₄)=(6,7) is impossible in these rows. This is not an obstruction to general tetrahedral representations and does not settle [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Six packets force equality digit by digit

The disc has 18 parameters, from two entire length-three and two entire length-six source cycles. Indeed, if their counts are t,s then t+2s=6; the chart-2 populations (3t,3s,3s) must each be at most seven by monic repeat division (all chart labels have global population nine, so neither chart can be monochrome). Thus t=s=2; both charts have populations (6,6,6). Each outer value has six parameters, exactly two for each chart-2 label, and every pair in the two-chart Cartesian grid occurs somewhere in the disc. For a fixed outer value, the two rational chart-2 parameters give different chart-4 labels: they belong to distinct length-three source cycles, distinguished by the relative outer/chart-4 phase.

Write T=a+3Z. A normalized read is called integral here if its polynomial after clearance at its own depth has integral coefficients. By the mixed packet bound the nonconstant minimum w lies in [6,b]. Thus the only nonintegral case is b=7, w=6. The polynomial cleared at six is integral (including its constant by evaluation) and reduces to a degree-six polynomial vanishing at every occupied first digit.

For such a nonintegral reader, let n(z) be the population at a first digit z and r(z) its multiplicity in that degree-six reduction. Monic division for each of the three exact label polynomials gives n(z)≤3r(z). Since there are 18 points and at most six root degrees, equality holds at every digit: each of the three labels occurs exactly r(z) times. A repeated root would make the read, after clearance at six, constant modulo nine on that first digit: the same-digit displacement of Z is divisible by 3 and the linear coefficient is divisible by 3. This contradicts taking different labels at depth seven. Consequently there are exactly six simple digits, each carrying three points with all three labels, and at each digit the labels are an affine bijection of the three second digits. All lifts here can be taken in the unramified compositum.

Both readers cannot be nonintegral: at a common simple digit the affine bijections would make the chart-2 and chart-4 label sets affinely equivalent over the residue field. Both triples, the roots of x³−x²+2 and x³−x²+1, have sum one. A stabilizer therefore has slope one; a nonzero translation has orbit a full F₃-line of sum zero. The affine equivalence would therefore be unique, Frobenius-fixed, and defined over F₃. Their Frobenius cycle types (1,2) and (3) make that impossible. This is the marked tournament dictionary step: the marked vertex permutation is transported by any such affine equivalence, so their equivariant structures cannot be identified, regardless of which ordinary A000568 class is used for the underlying board.

## Outer separation and the surviving digit pattern

The outer normalized read at depth six reduces to a sextic U and separation d is at least six. Suppose only one read is nonintegral. Each of its six simple digits has three points. If d>6, the six digits lie over one normalized outer target, so all are simple also in U; there is one point for each of the three outer values in each digit by monic division. Differences of the normalized outer values between points at a digit have valuation d−6, the same as the input differences in Z. In the nonintegral reader's depth-six normalization those differences have valuation one. Hence d=7, and every digit gives an affine bijection from the same three normalized outer labels at next precision to the nonintegral reader's labels. Trivial target stabilizer makes these six affine maps identical. The integral reader is constant on each digit, and each integral label occurs six times, so two digits give the same integral label. These repeat the full exact tuple at every outer value, impossible. Thus d=6.

When d=6, each first digit has a single outer value. If chart 2 is integral, each outer value requires at least three digits because all three chart-2 labels occur there. This contradicts six digits for a nonintegral chart 4. The only possible nonintegral reader is therefore chart 2. The two rational chart-2 points over each outer value give distinct digits, since the integral chart-4 labels differ. Thus exactly two digits occur over each outer value, each with all three chart-2 labels and constant chart 4. Each digit is in F₂₇ because it carries a rational chart-2 point with the other two labels in the unramified cubic. Monic division of the exact outer and exact chart-4 equations gives a triple root of U−u and Y−y at each of the six digit sites, where Y is the integral chart-4 reduction. Therefore U′ and Y′ have six double zeros; their degrees are at most six. They vanish identically, and U,Y lie in F₃[Z³]. In particular the degree-seven coefficient of Y vanishes even when b₄=7. More explicitly, with W=Z³, write U=aW²+bW+c (a nonzero) and Y=eW²+fW+g. Then Y−(e/a)U is affine of **nonzero** slope in W because the two chart-4 labels in each fixed outer fiber are different. This necessary structure is suitable for a first-lift test.

## The two-integral case is excluded

With both reads integral, d>6 would put the nine distinct chart pairs on at most six digits, impossible. For d=6, all 18 marked parameters have distinct first digits (different outer values are already separated, and within one outer value the ordered chart pair is unique). The two reduced reads each have degree six or seven by repeat division. If at least one has degree seven, the replay below excludes 18 common sites even with the outer equation ignored. The exact maxima for two degrees (6,7), (7,6), (7,7) are respectively 12, 12, 9, among polynomials that separately have at least 18 eligible sites. The field F₇₂₉ suffices for every first digit because each parameter is in the unramified compositum of the three actual label fields.

If both reductions are sextic, the [degree-six composition identity and quadratic-L normal form](./cauchy_pollock_all_triple_cap_six_20261212.md#4-sextuple-rational-residues-also-fail-at-cap-six) still apply. At depth at most seven each first mod-9 correction has degree at most eight, since coefficients at order j in the original first-scale integral polynomial have valuation at least j before clearance. The repair E(L)+2XA+2YB has degree 16 with nonzero leading coefficient from E=L⁸+2L⁶+2 and deg L=2; each of the adjustable terms has degree at most 14. It cannot vanish on the 18 digit sites.

## Archival transfers and replay

[March Burnside enumerator](https://github.com/eliottcassidy2000/math/commit/24654d464722c9ef90215d8e1752fa3ba61e8395): keep the permutation action before quotienting. [June Witt/necklace census](https://github.com/eliottcassidy2000/math/commit/123ce1a4cfb0365edc87f27f61867a430288890e): recover local packet equality from a saturated total, not just an average. [October doubly regular doubling](https://github.com/eliottcassidy2000/math/commit/0d8aa0df3f3863f9f365be5299d6581c98c536a0): make the transport unique before descending it. These are proof-design analogies; neither tournament enumeration nor the closed-walk formula gives the 3-adic conclusion.

The replay constructs F₂₇ using x³−x−2, then adjoining a square root of 2. It builds membership bitsets for the two cubic label sets, evaluates every degree-six and degree-seven F₃ polynomial, discards those with fewer than 18 eligible values of Z, and intersects the remaining bitsets. It imposes no heuristics or probability assumption.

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


const powers=Array.from({length:N},(_,z)=>{let p=1,out=[];for(let j=0;j<=7;j++){out.push([0,p,A(p,p)]);p=M(p,z);}return out;});
const addTable=Array.from({length:N},(_,i)=>Uint16Array.from({length:N},(_,j)=>A(i,j)));
const P2=Uint8Array.from({length:N},(_,i)=>P(i,2)===0),P4=Uint8Array.from({length:N},(_,i)=>P(i,1)===0);
const polys=Array.from({length:3**8},(_,v)=>Array.from({length:8},(_,j)=>Math.floor(v/3**j)%3));
function bank(mask){const out=[[],[]];for(const f of polys){if(!f[6]&&!f[7])continue;let s=new Uint8Array(N),n=0;
for(let z=0;z<N;z++){let a=0;for(let j=0;j<8;j++)if(f[j])a=addTable[a][powers[z][j][f[j]]];
if(mask[a]){s[z]=1;n++;} }
if(n>=18)out[+!!f[7]].push({f,s,n});}
return out;}
const X=bank(P2),Y=bank(P4),hits=[];
for(const [A,B] of [[X[0],Y[1]],[Y[0],X[1]],[X[1],Y[1]]]){
 let max=0,n=0;const examples=[];
 for(const x of A)for(const y of B){
 let z=0;for(let i=0;i<N;i++)z+=x.s[i]*y.s[i];
 max=Math.max(max,z);if(z===18){n++;if(examples.length<3)examples.push([x.f,y.f]);} }
 hits.push({max,n,examples});
}
if(hits.map(h=>h.max).join()!=='12,12,9'||X.map(x=>x.length).join()!=='48,126'||Y.map(x=>x.length).join()!=='132,180')throw Error('sextuple cap-seven census');
console.log({X:X.map(x=>x.length),Y:Y.map(x=>x.length),hits});

```
