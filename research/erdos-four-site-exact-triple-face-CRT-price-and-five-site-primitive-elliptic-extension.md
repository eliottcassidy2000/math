# Exact four-site exponent ledger and a primitive five-site elliptic extension
2026-12-22. Extends [Heraclitus's three-site moment](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md), [Gauss's four-site correction bracket](https://github.com/eliottcassidy2000/math/blob/2a5db0e0037975a57b201ced647caaae11bab189/research/gauss-erdos-four-site-critical-moment-discriminant-budget.md), and the independently discovered [Hardy primitive elliptic four-face construction](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/hardy-erdos-four-site-primitive-elliptic-discriminant-attraction.md). The new additions are a uniformly exact leading full-part ledger, the primitive extension to FIVE sites, the all-height exponent conclusion for the primitive families, and the full-face obstruction within this same family. No resolution of the secondary coefficient bracket or pointwise Erdős #367 is asserted.

## 1. Uniform four-site leading ledger
At distinct ordered offsets a_1,…,a_4 of diameter ≤X define w_p(v)=1 for v≤1 and p^(v/2) otherwise, M_p=E w_p(v_p(x)), and A_4=∏_p E[∏_i w_p(v_p(x−a_i))]/M_p^4 for independent local Haar x. Define
 g=gcd(all six differences);
 G=lcm_over_the_four_triples gcd(the three differences in that triple);
 B_2(n)=∏_(p^j||n,j≥2) p^j.
Then with L=log X, uniformly over all four-site configurations,
 
 **log A_4 = (log B_2(g)+log B_2(G))/2 + O(L/log L).**
 
The lower error can in fact be sharpened to −O(log L) without any structural assumptions. This differs from simply bounding τ(discriminant) or using untruncated gcds: a shared first digit alone earns no powerful-part height.

Proof. At prime p put h=v_p(g), k=v_p(G), K=max pair valuation, f(t)=t for t≥2 and 0 otherwise. Through depth h all four roots share a ball. If k>h there is exactly one three-root branch beyond h, ending at k; at every deeper layer clusters have size at most two. This uniqueness follows because two distinct triples of four share two elements, so cannot be disjoint clusters. The maximal positive local height exponent for the truncated w_p is E=(f(h)+f(k))/2.

For lower bound, if h≥2, take one common ball at depth k containing at least three roots; its measure p^-k times the three weights ≥p^(3k/2) and remaining weight ≥p^(h/2) gives p^E. If h≤1 but k≥2, take the corresponding triple ball, ignore the fourth weight, and obtain p^(k/2). Otherwise E=0 and the integrand is at least one.

For upper bound, partition x by its largest root valuation t. At each t there are at most four occupied cylinders, each measure ≤p^-t. For t≥2, sum the contributing exponents using the path of nested root sets S_j (size s_j): the truncated sum of valuations is s_2+Σ_(j=2)^t s_j, since roots with depth only one do not count even their first unit of valuation. If h≥2 the path earns 1 per common four-root layer and 1/2 per triple layer, then at most 0 from a pair or −1/2 from a singleton. If h≤1 the first two counted layers are those with roots in S_2; at most three roots can be there unless h≥2. This gives at most k/2 on a triple branch and 0 without one. Thus the absolute moment is ≤C(1+K)p^E for an absolute C: the finite layers t≤K contribute at most four copies of p^E per layer, while t>K has singleton increments −1/2 and a geometric tail. Layers t=0,1 cost at most one. In particular no more powers are hidden in the pair-only tail.

At primes p² dividing no pair difference the positive-valuation-weight events are disjoint, and normalized factor (1+4(M_p−1))/M_p^4 is 1+O(p^-2), with positive convergent full product. On the remaining primes the lower normalization loses at most O(Σ_(p|Δ)1/p)=O(log L) for discriminant Δ=product of six differences. The upper error is O(Σ_(p|Δ)log(2+K_p))=O(L/log L): for p≤sqrt L use O(sqrt L log L), for larger p use log(2+K)≪K and ∑ K log p≤log Δ≤6L. The leading sum ∑ E log p gives the displayed formula.

At each layer the four-root reward is 1 and its pair cost is 6; the triple reward 1/2 and pair cost 3; all other branches pay nonnegative pair cost without reward. Hence 3(f(h)+f(k))≤Σ_pair v_p(diff) and B_2(g)B_2(G)≤Δ^(1/3)≤X². Common-trunk APs reach leading exponent 1, as already known. The ledger also proves that every leading near-extremizer spends o(L) on the surplus pair-layer budget:
 Σ_pair log(diff) − 3 log B_2(g)−3 log B_2(G)=o(L).
In particular all six edges have log-length L−o(L); pair-only depth and wasted first digits together have subleading price.

## 2. Primitive elliptic families: four AND five sites
Use the congruent-number curve y²=x³−36x and P=(12,36). Its double has x=25/4, so P is nontorsion by [Nagell–Lutz](https://wstein.org/edu/124/lectures/lecture27/lecture27/node5.html). For nP with coordinates x,y away from degenerate points, define the positive rational right triangle with legs |(x²−36)/y|, |12x/y| and hypotenuse |(x²+36)/y|. It has area 6; the [congruent-number square AP correspondence](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/3squarearithprog.pdf) gives three rational square roots u=|leg1−leg2|/2, v=hyp/2, w=(leg1+leg2)/2 with common square difference6. Clear their least common denominator t. Write a=A²,b=B²,c=C² for cleared square roots, d=6t². Then b−a=c−b=d, and gcd(A,B,C,t)=1.

The four integers a,b,c,d are pairwise coprime. A shared prime of two roots outside 2,3 forces the third root and t divisible by that prime, by the two progression equations; a prime dividing t and any root forces all roots divisible. The modulus8 square test forces t even (no two square residues differ by6 mod8), hence all roots odd by primitivity. If 3 divides any root, all three are multiples of3; then either 3 divides t in contradiction to primitivity, or 6t² has 3-valuation exactly one, impossible between two squares divisible by9. These eliminate the exceptional prime cases as well.

The four original offsets 0,ab,ac,bc have global gcd1 and six differences ab,ac,bc,ad,2bd,cd. The triple gcds are exactly a,b,c,d; hence G=abcd. Each factor is square-powerful except possibly a single factor3 in d. Therefore the uniform ledger gives log A_4=(1/2)log(abcd)+O(log X/log log X), where X_site=bc. Hardy's exact local lower estimate gives A_4≫sqrt(abcd). The construction is *primitive*: no large common scale has been hidden in the offsets.

**Now adjoin the fifth offset a².** It is distinct and lies between 0 and ab. The global gcd remains1. Its four face congruences are:
- modulo a: 0,ab,ac,a² coincide (four sites);
- modulo b: 0,ab,bc coincide (three);
- modulo c: 0,ac,bc coincide (three);
- modulo d: ab,ac,bc,a² coincide (four), since a≡b≡c mod d.

For a prime power p^e||one of these pairwise coprime factors, e≥2, an s-site cluster yields local moment at least p^((s/2−1)e) by the exact measure p^-e of that ball. Additional sites can only increase its integrand, which is ≥1. Products of the marginal denominators over primes dividing the ten differences contribute at worst exp(O(log log X_site)); outside these primes use the positive convergent disjoint-tail baseline. The deficient 3 factor of d costs at most a fixed constant. Thus
 A_5(0,a²,ab,ac,bc) ≥ a d sqrt(bc) / exp(O(log log X_site)).
Whenever a,b,c,d are all comparable, this is X_site^(3/2−o(1)). In particular the primitive bounded-gcd family reaches the five-site COMMON-TRUNK exponent 3/2. Riemann's general five-site upper bound 5/3 and the possible improvement above 3/2 remain open.

## 3. From an infinite sequence to every diameter scale
We may take n with nP in a fixed small compact real neighborhood of P, where the three rational square roots are bounded and positive and their ratios are bounded away from zero and infinity. The real projective elliptic curve is a compact group; in the closure of the cyclic subgroup generated by P each orbit under translation by P is dense, so visits to this neighborhood have bounded gaps by a finite subcover (equivalently use the [real elliptic circle group](https://people.math.harvard.edu/~elkies/M223.24/index.html)). Along these n, a,b,c,d≍t² and X_site=bc≍t⁴.

The denominator t is the reduced denominator of the middle rational root v, because adding and subtracting the integral difference6 from v² preserves each negative prime valuation, so the three root denominators are identical. The duplication formula gives v²=x(2nP). The [canonical height theorem, Silverman's *Arithmetic of Elliptic Curves*, VIII.9](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf) gives h(x(nP))=κ n²+O(1), κ>0. Since h(v²)=2h(v) and v stays in a bounded positive interval, log t=h(v)+O(1)=2κ n²+O(1). Therefore log X_site=8κ n²+O(1). The bounded gaps between admissible n give asymptotically no logarithmic gap between consecutive available diameter scales. For every sufficiently large X, choose an admissible scale X_site≤X with log X_site=(1+o(1))log X. Consequently the maximum among gcd-one four-site configurations is X^(1+o(1)) at ALL scales, and the analogous gcd-one five-site maximum is at least X^(3/2−o(1)) at all scales.

## 4. Why this family has an exact three-full-face obstruction for a new site
Suppose a further integer z is restricted to magnitude O(X_site) and has to join three of the original four full face congruences (0 mod a,0 mod b,0 mod c,a² mod d). If it joins a,b,c then abc divides z, and abc/X_site=a→∞, so z=0 (an existing site). Otherwise it joins d and two of a,b,c, whose product is e, say e=ab. The required arithmetic is z≡0 mod e and z≡a² mod d. Pairwise coprimality and e≡a² mod d give z=e(1+j d). For z=O(X_site), d→∞, e≍X_site, hence j=0, another already existing site. Thus any distinct fifth site can join at most two FULL face congruences at this size; a² attains two. This does not prohibit joining many proper prime-power components of three or four faces, nor other offset families. It pinpoints the difference between whole-face and decomposed prime budgets near the 3→4→5 transition.

## Three fresh archived mechanisms
- [Marked-color congruent-number Selmer tournament law](https://github.com/eliottcassidy2000/math/commit/8ec472d56a659121d84604dbc19488f271186f08) retains the individual twist prime and rank certificate. The present construction uses a fixed area-six positive-rank curve and its actual rational points, not a Selmer distribution, and carries their primitive gcd information into a CRT objective.
- [Three equally spaced prime eta tapes, minimal step455](https://github.com/eliottcassidy2000/math/commit/3ff3819976f01ebe3fa1262173d7924cb1770b51) uses three squares in AP as a finite congruent-number dictionary. Here the same AP geometry is a source of four coprime full-part factors and then five named offsets, distinct from the problem of APs of four squares.
- [Moving Pell triple exact primitive gate](https://github.com/eliottcassidy2000/math/commit/4cd7471198b7b6efeac401bdb79e15f9db503e69) separates a real primitive witness from a scaled family. Here the least denominator and the 2,3 residue constraints prove gcd1 even though all four face factors grow; adding a² does not introduce any global scale.

## Exact replays
2,400 local residue-tree checks over primes 2,3,5,7,11 in Q(sqrt(p)), 595 exact saturated pair-layer leading budgets. Ten rational elliptic multiples replayed with exact BigInt fractions, gcd1, pairwise coprime a,b,c,d, G=abcd; all five-site full-face congruences checked. Second multiple has t=140 and first roots 1151,1201,1249; max offset2250147002401. The tenth diameter has 309 decimal digits.

Run separately:
```js
function gp(p,j){return j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n]}
function mul(a,b,p){return [a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}
function add(a,b){return [a[0]+b[0],a[1]+b[1]]}function scale(a,n){return a.map(x=>x*n)}function pow(a,k,p){let q=[1n,0n];while(k--)q=mul(q,a,p);return q}
function cmp(a,b,p){let x=a[0]-b[0],y=a[1]-b[1];if(!x)return y<0n?-1:y>0n?1:0;if(!y||x>0n&&y>0n||x<0n&&y<0n)return x>0n?1:-1;let z=x*x-p*y*y;return x>0n?(z>0n?1:-1):(z>0n?-1:1)}
function v(x,p){x=x<0n?-x:x;if(!x)throw Error("distinct");let i=0;while(x%p===0n){x/=p;i++}return i}
function info(A,p){let vals=[],tr=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)vals.push(v(A[j]-A[i],p));for(let i=0;i<4;i++){let S=A.filter((_,j)=>i!==j);tr.push(Math.min(v(S[1]-S[0],p),v(S[2]-S[0],p),v(S[2]-S[1],p)))}let h=Math.min(...vals),k=Math.max(...tr),K=Math.max(...vals);return{h,k,K,E2:(h>=2?h:0)+(k>=2?k:0),pair:vals.reduce((a,b)=>a+b,0)}}
function moment(A,p,K){let den=p**BigInt(K+2),out=[0n,0n];function weight(d){return d>=2?gp(p,d):[1n,0n]}
function dfs(S,d,outer){if(d===K+1){if(S.length!==1)throw Error("leaf");let tail=d===1?[2n*p-1n,1n]:scale(add(gp(p,d),gp(p,d-1)),p);out=add(out,mul(outer,tail,p));return}
let base=p**BigInt(d),groups=new Map();for(let a of S){let t=String(a/base%p);if(!groups.has(t))groups.set(t,[]);groups.get(t).push(a)}
let W=weight(d);if(BigInt(groups.size)<p)out=add(out,scale(mul(outer,pow(W,S.length,p),p),(p-BigInt(groups.size))*p**BigInt(K+1-d)));for(let T of groups.values())dfs(T,d+1,mul(outer,pow(W,S.length-T.length,p),p))}
dfs(A,0,[1n,0n]);return{out,den}}
let tests=0,ties=0;for(let p of[2n,3n,5n,7n,11n])for(let t=1;t<=40;t++)for(let r=1;r<=12;r++){let d=BigInt(t),e=d+BigInt(r),f=e+BigInt((t*r)%17+1);let A=[0n,d,e,f],I=info(A,p),{out,den}=moment(A,p,I.K),lo=scale(gp(p,I.E2),den),hi=scale(lo,BigInt(20*(I.K+2)));if(cmp(out,lo,p)<0||cmp(out,hi,p)>0||3*I.E2>I.pair)throw Error("bound");if(3*I.E2===I.pair)ties++;tests++}console.log({tests,ties})
```
```js
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}function lcm(a,b){return a/gcd(a,b)*b}
function rat(a,b=1n){if(b===0n)throw Error("den");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]);
function plus(P,Q){if(!P)return Q;if(!Q)return P;let[x,y]=P,[u,v]=Q;if(String(x)===String(u)&&String(y)===String(neg(v)))return null;let s=String(x)===String(u)? div(sub(mul(rat(3n),mul(x,x)),rat(36n)),mul(rat(2n),y)):div(sub(v,y),sub(u,x));let z=sub(sub(mul(s,s),x),u),w=sub(mul(s,sub(x,z)),y);if(String(mul(w,w))!==String(sub(mul(mul(z,z),z),mul(rat(36n),z))))throw Error("curve");return[z,w]}
function witness(P){let[x,y]=P,a=div(sub(mul(x,x),rat(36n)),y),b=div(mul(rat(12n),x),y),c=div(add(mul(x,x),rat(36n)),y);a=[abs(a[0]),a[1]];b=[abs(b[0]),b[1]];c=[abs(c[0]),c[1]];let u=div(sub(a,b),rat(2n)),v=div(c,rat(2n)),w=div(add(a,b),rat(2n));u=[abs(u[0]),u[1]];let t=lcm(lcm(u[1],v[1]),w[1]),X=u[0]*(t/u[1]),Y=v[0]*(t/v[1]),Z=w[0]*(t/w[1]);let A=X*X,B=Y*Y,C=Z*Z,D=6n*t*t;if(B-A!==D||C-B!==D||gcd(gcd(gcd(X,Y),Z),t)!==1n)throw Error("AP");let O=[0n,A*B,A*C,B*C];let G=gcd(gcd(O[1],O[2]),O[3]),T=[gcd(O[1],O[2]),gcd(O[1],O[3]),gcd(O[2],O[3]),gcd(O[2]-O[1],O[3]-O[1])],J=T.reduce(lcm,1n);if(G>36n||A*B*C*D%J!==0n)throw Error("gcd");
let factors=[A,B,C,D];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(gcd(factors[i],factors[j])!==1n)throw Error("pairwise primitive");let F=[...O,A*A];if(new Set(F.map(String)).size!==5)throw Error("distinct five");let hs=[4,3,3,4],vs=[0n,0n,0n,A*A];for(let i=0;i<4;i++)if(factors[i]>1n&&F.filter(x=>(x-vs[i])%factors[i]===0n).length!==hs[i])throw Error("face");return {t:String(t),roots:[X,Y,Z].map(String),maxOffset:String(O[3]),g:String(G),trunkLCM:String(J),productOverLCM:String(A*B*C*D/J),ratio:Number(A*B*C*D/(O[3]))/Number(O[3])};}
let P=[rat(12n),rat(36n)],Q=null,out=[];for(let i=1;i<=10;i++){Q=plus(Q,P);let w=witness(Q);out.push({i,...w})}console.log(out.map(z=>({i:z.i,tDigits:z.t.length,XDigits:z.maxOffset.length,commonGCD:z.g,LCMratio:z.productOverLCM,first:z.i===1?z.roots:undefined})))
```

These are limiting CRT-moment exponents and physical offset constructions. No uniform moving-offset transfer for the new 4/5-site tails, secondary correction determination, or conjecture #367 pointwise bound is claimed.
