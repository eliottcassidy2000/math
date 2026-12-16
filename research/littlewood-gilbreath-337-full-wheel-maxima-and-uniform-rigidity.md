# Monochromatic rigidity near half a wheel, and all 337-wheel maxima

On the one-nonsquare lanes, let H be the quadratic subgroup, P=|H|, and suppose **2 and 3 generate H**, ord(2)=m≥20, and [H:<2>]=w≥3. Then every inclusion-minimal full-mask wheel cover with at least P−2 arms has all its marks on one quadratic shore. This is a uniform rigidity criterion, not a claim that a fixed ratio attains the upper bound at every prime. It makes the [241 five-fiber calculation](https://github.com/eliottcassidy2000/math/blob/9daa360b64919200e45871156bac752b2308699f/research/heraclitus_gilbreath_241_exact_full_wheel_maximum_118.md) analytic and gives every maximum bank at the new exceptional prime 337.

## The uniform growth veto

Use the [two multiplier-bank inequalities](https://github.com/eliottcassidy2000/math/blob/22a4a2750fbe3d184139bb7444a0129d0013588f/research/gilbreath-full-wheel-241-exact-maximum-118.md): for the marks S and J={1,2,3,4,6,8}, they imply |JS|−|S|≤3(p−1−2|S|)≤12. Since J is square, the growth adds across shores.

On either shore, partition by cosets of <2>, indexing them cyclically under multiplication by 3. For an occupancy vector n_i, the shifts 1,2,4,8 expand a nonempty fiber to at least f(n)=min(m,n+3), while 3,6 supply at least g(n)=min(m,n+1) points in the next fiber. Set f(0)=g(0)=0. The possible wrap within a fiber changes only its rotation. Its aggregate growth is at least Σ_i (max(f(n_i),g(n_(i−1)))−n_i). This is at least max n_i−min n_i, because g(n)≥n and the sum of positive drops around the cycle controls the range.

For any minority size between 4 and (P−2)/2 (the same argument holds up to (P−1)/2), this growth is at least eight:
- With an empty fiber and a nearly full one (occupancy at least m−2), the range is at least m−2. Otherwise each occupied fiber gains three from f. With at least two occupied fibers, a last occupied fiber before a zero supplies at least two more. With just one occupied fiber of size n≥4 the growth is at least 3+n+1≥8.
- With no empty fiber and no nearly full fiber, the internal gain is 3w≥9. With a nearly full fiber, the average occupancy is less than m/2, so the range is at least m−2−m/2≥8.

Meanwhile the majority grows by at least five by [Kneser](https://arxiv.org/abs/1303.3539). Indeed if the stabilizer is all of H, growth is P minus the majority size, at least five when the minority is at least four. For a proper stabilizer of order t, the growth lower bound is t times the number of extra stabilizer cosets hit by J. At t=1 it is five. At t=2 or 4, no two members of J are antipodal, since p≥121; each stabilizer coset then contains at most t/2 members of J. At t=3, failure to grow by at least five would force J to be two full cosets, so as 1∈J an element x of order 3 would lie in J. This is impossible because x²+x+1≤73<p. At t≥5 there are at least two cosets, since 2 and 3 generate the whole shore. Thus minority size four or more would force combined growth at least thirteen.

Minorities of size one through three are impossible too. At most five marks are missing from the majority shore, so each same-shore address has at least two majority preimages out of its seven potential preimages. A majority mark must therefore use the unique nonsquare multiplier to get any private address. This leaves at most five unclaimed positions in the minority shore, yet any minority mark hits seven distinct positions on that shore and spoils one of the majority's private addresses. This proves the claim. The r=P case was already excluded by the universal bound.

## The 337 classification

At p=337, 3 has order 168 and 2 has order 21, so w=8. The all-ratio [maximum is 166](https://github.com/eliottcassidy2000/math/blob/f4fad0f4b0f8611798126a6b8e3a36834798a170/research/littlewood-gilbreath-full-wheel-exact-quadratic-lane-maxima.md), and every attaining bank is monochromatic by the theorem. Its opposite shore needs exactly two stem addresses and all other addresses there must be private, so the marks are forced. There is one normalized bank at each of the following fourteen ratios, and none elsewhere:
```
33,34,36,104,168,199,216,218,229,245,250,306,332,334.
```
K=0 cannot give a bank of this size since the continuations then have identical residues. Each listed bank passes the direct cover/private-hole checks and can isolate the target wheel by the same CRT construction as the original maximum note. These are synthetic banks, not consecutive primes. The rigidity criterion does not include the third exception p=167, where 2 generates the square subgroup by itself.

## Replay

```js
function pow(x,n,p){let a=1;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)a=a*x%p;return a}
function details(p){
 const sq=x=>pow((x%p+p)%p,(p-1)/2,p)===1;
 const P=(p-1)/2,J=[1,2,3,4,6,8],checks=[];
 for(let t=1;t<P;t++)if(P%t===0)checks.push([t,t*(new Set(J.map(x=>pow(x,t,p))).size-1)]);
 let lo=100,Q=[];
 for(let c=0;c<p;c++){
  let x=0,A=[0];for(let j=0;j<16;j++)A.push(x=(x+c+(j<8?1-j%2:5))%p);
  const V=[...new Set(A.map(y=>(y-x+p)%p))].filter(Boolean);
  const n=V.filter(sq).length,h=Math.min(n,V.length-n);
  if(h<lo){lo=h;Q=[]}if(h===lo)Q.push([c,n,V.length]);
 }
 return [p,lo,Q,checks.filter(a=>a[1]<5)];
}const [p,lo,eq,gaps]=details(337);
if(lo!==2||gaps.length||String(eq.map(x=>x[0]))!=='33,34,36,104,168,199,216,218,229,245,250,306,332,334')throw Error('ratios');
const Q=x=>pow(x,168,p)===1;let z=1;
for(let i=1;i<=168;i++){z=z*3%p;if((z===1)!==(i===168))throw Error('3 order');}
z=1;for(let i=1;i<=21;i++){z=z*2%p;if((z===1)!==(i===21))throw Error('2 order');}
const bad=Q(5)?7:5;if(Q(bad)||Q(5)===Q(7)||eq.some(([c,s,n])=>s===2&&n===4))throw Error('character');for(const [c,s,n] of eq){
 let x=0,R=[0];for(let j=0;j<16;j++)R.push(x=(x+c+(j<8?1-j%2:5))%p);
 const V=new Set(R.map(y=>(y-x+p)%p)), A=[];
 for(let h=1;h<p;h++)if(Q(h)===(s!==2)&&!V.has(h*bad%p))A.push(h);
 const C=new Uint8Array(p);for(const h of A)for(let j=1;j<=8;j++)C[h*j%p]++;
 if(A.length!==166||A.some(h=>C[h*bad%p]!==1)||C.some((n,i)=>!n&&!V.has(i)))throw Error('bank');
}
```
